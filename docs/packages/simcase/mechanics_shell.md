# Plates and shells (`mechanics.plate2d`, `mechanics.shell3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_shell.md)

[Documentation home](../../README.md)

Two document types solve static plates and shells on a rectangle document (geometry form `rect`, a structured grid
of `mesh.subdivision_count` [nx, ny] cells):

- `mechanics.plate2d`: the rectangle is the plate's mid-surface. Without `layers` it is an isotropic
  [Reissner–Mindlin plate](../galerkin/mindlin_plate.md) (`galerkin.mindlin_plate.solve_mindlin_plate`); with
  `layers` a [laminated plate](../galerkin/laminated_plate.md) (`galerkin.laminated_plate.solve_laminated_plate`).
- `mechanics.shell3d`: the rectangle is the parameter domain of a `surface` (a plane, a cylinder or a sphere),
  meshed by `galerkin.mesh.parametric_shell_mesh` with its alternating cell diagonals. Without `layers` it is an
  isotropic [shell](../galerkin/shell.md) (`galerkin.shell.solve_shell`); with `layers` and `material_axis` a
  laminated shell (`galerkin.shell.solve_laminated_shell`).

Studio runs both on its [Plates and shells](workspace.md#plates-and-shells) page (edit, run, deformed surface, ply
stack); without Studio they run headless as any document. The sides of the rectangle are `left`, `right`, `bottom` and
`top`.

```json
{
  "openphysics": "0.3",
  "name": "Scordelis-Lo roof under self-weight",
  "geometry": {"length_unit": "m", "depth": null,
               "domain": {"xmin": 0, "xmax": 25, "ymin": 0, "ymax": 17.453292519943}},
  "materials": {},
  "mesh": {"subdivision_count": [32, 32]},
  "physics": {"roof": {"type": "mechanics.shell3d", "surface": {"type": "cylinder", "radius": "25 m"},
    "youngs_modulus": "432 MPa", "poisson_ratio": 0, "thickness": "0.25 m",
    "traction": ["0 Pa", "0 Pa", "-90 Pa"],
    "held": {"left": ["uy", "uz"], "right": ["ux", "ry", "rz"], "bottom": ["uy", "rx", "rz"]}}}
}
```

This is `examples/simcase/shell_scordelis_lo_roof.json`: a quarter of the Scordelis–Lo roof (radius 25 m, half length
25 m, the arc of 40° written as its length R θ), a rigid diaphragm at the end (`left`), symmetry at the middle
(`right`) and along the crown (`bottom`); the edge `top` is free. The other examples are
`plate_mindlin_square.json` (an isotropic clamped plate), `plate_angle_ply_clamped.json` (a clamped [45/−45]
laminate) and `shell_cross_ply_panel.json` (a clamped [0/90] cylindrical panel whose material axis is not along the
cylinder's). The three examples with a named laminate and a failure criterion are on the
[laminates](mechanics_laminate.md) page.

```python
from simcase import Document, run
roof = run(Document.load("shell_scordelis_lo_roof.json"))
roof.solved.displacement          # (N + E, 3) m, vertices then edge midpoints, global axes (galerkin's ShellResult)
roof.arrays()["moment_per_width"] # (T, 3) N m/m per triangle, in its frame (frame_transform)
roof.summary()["strain_energy"]
```

## Keys

| Key | Type | Meaning |
|---|---|---|
| `youngs_modulus`, `poisson_ratio`, `thickness` | both | an isotropic section, on the physics entry (no `layers`) |
| `layers` | both | `[{"material": m, "thickness": t, "rotation": θ}]`, plies bottom to top; θ (absent 0) from x (plates) or from the projected `material_axis` (shells) |
| `shear_correction_factor` | both | k, absent 5/6 |
| `gauge_pressure` | both | Pa, uniform. Plates: on the top face, the load −p along z. Shells: on the side the facet normals point away from, the load −p n |
| `point_forces` | both | `[{"position": [x, y], "force": Fz}]` (plates, N along z) or `[{"position": [x, y, z], "force": [Fx, Fy, Fz]}]` (shells); each position must be a mesh vertex |
| `temperature_change`, `temperature_gradient` | both, layers only | K at the mid-surface and K/m through the thickness, uniform |
| `supports` | plate, required | `{side: "clamped" \| "simply_supported" \| "simply_supported_soft"}` |
| `membrane_supports` | plate, layers only | `{side: "fixed" \| "normal" \| "tangential"}`: the in-plane displacement |
| `surface` | shell, required | `{"type": "plane"}`, `{"type": "cylinder", "radius": R}` or `{"type": "sphere", "radius": R}` |
| `material_axis` | shell, layers only (required there) | `[x, y, z]`, global: projected on each facet it is the fibre angle zero |
| `traction` | shell | `[x, y, z]` Pa per unit mid-surface area, global (self-weight, snow) |
| `held` | shell, required | `{side: ["clamped"] or components}`, components of ux, uy, uz, rx, ry, rz (global axes), held at zero on every vertex and edge midpoint of the side |
| `laminate`, `failure` | both | a laminate named in `materials`, and a failure criterion: [laminates](mechanics_laminate.md) |
| `materials.<m>` | layers | an isotropic ply (`youngs_modulus`, `poisson_ratio`, optional `linear_expansion_coefficient`) or `orthotropic` |
| `materials.<m>.orthotropic` | layers | `{"youngs_modulus": [E1, E2], "poisson_ratio": ν12, "shear_modulus": [G12, G13, G23], "linear_expansion_coefficient": [α1, α2]}` (the last optional) |

The surfaces map the parameters (u along x, v along y, both lengths) to space: a plane (u, v, 0); a cylinder about x,
(u, R sin(v/R), R cos(v/R)), v the arc length from +z; a sphere, θ = u/R the colatitude and φ = v/R the longitude,
(R sin θ cos φ, R sin θ sin φ, R cos θ). An isotropic section takes no `materials` (as every rectangle document,
whose material is on the physics entry); the materials of a laminate are its plies. `orthotropic` is read by these
two types only; any other physics refuses it by name.

Refused before any solve, each with one error diagnostic:
- in the section: `layers` together with `thickness`, `youngs_modulus` or `poisson_ratio`, or an empty `layers`; no
  section; a ply whose material is unknown, gives neither isotropic properties nor `orthotropic`, or gives both; an
  orthotropic record with the wrong counts, or one galerkin's `OrthotropicPly` refuses (its message, for example
  ν12² E2/E1 ≥ 1);
- in the loads and supports: temperatures or `membrane_supports` without layers; an unknown side or component;
  `held` entries that repeat a component or mix `"clamped"` with components; a point force not at a mesh vertex
  (within 1e-9 of the domain's size), or two at one vertex; a surface without its radius, a plane with one, or a
  parameter range beyond the surface (a cylinder's v outside ±πR, a sphere's u outside [0, πR]); `material_axis`
  on an isotropic shell, or a laminated shell without it;
- other keys: the other type's keys (`supports` on shells, `held`, `traction`, `surface` on plates),
  `element_order`, `prescribed_displacement`, `body_force_density`, `frequency`; a mesh key other than
  `subdivision_count`.

Supports that leave a rigid motion free are refused by the engine; the message comes back as `E-CONTRACT` at the
physics entry.

## Results

`mechanics.plate2d-result-v1` (layout `plate2d-p2-tri-v1`) and `mechanics.shell3d-result-v1` (layout
`shell3d-p2-facet-v1`), saved as `summary.json`, `fields.npz`, `model.json` and `log.txt`.

| Array | Shape | Unit | |
|---|---|---|---|
| `node_coordinates`, `triangles`, `edges` | (N, 2 or 3), (T, 3), (E, 2) | m | the mesh (shells: the mapped vertices); `edges` orders the midpoints |
| `deflection` | (N,) | m | plates |
| `rotation`, `displacement` | (N + E, 2 or 3) | rad, m | vertices then edge midpoints; the isotropic plate solves no in-plane displacement |
| `curvature`, `strain` | (T, 3) | 1/m, 1 | plates, at each triangle's centroid, [xx, yy, xy] (`strain` laminates only) |
| `membrane_force_per_width`, `moment_per_width`, `shear_force_per_width`, `transverse_shear_strain` | (T, 3), (T, 3), (T, 2), (T, 2) | N/m, N m/m, N/m, 1 | per triangle (shells: in each facet's frame; no `transverse_shear_strain`) |
| `frame_transform` | (T, 3, 3) | — | shells: each facet's frame, rows e₁, e₂, n |
| `applied_force`, `reaction_force` | (N,) or (N, 3) | N | at the vertices |

The summary adds the engine function, the mesh counts, the strain energy, the largest displacement, the summed
reaction and, for a laminate, the plies and the laminate's A, B, D and A_s (`galerkin.laminated_plate.laminate_stiffness`).

## Is the mesh fine enough?

One mesh cannot tell. On a coarse mesh of a thin curved shell the displacement can be wrong by tens of per cent and look smooth.
`"results": {"mesh_check": true}` solves the document a second time on another grid and reports how much the displacement
**changed**. It is off by default; a curved shell that runs without it says so in the summary and the log.
The check finds coarse grids in the cases below, but **its 5 % limit is not validated**: the gates registered for it had too few
cases to be judged.

```json
"results": {"mesh_check": true}
```

> between 8 x 8 and 16 x 16 cells the displacement changed by 2.11 % of its largest value after the closest rigid motion is taken
> out, and by 0.918 % with it left in (the 5 % limit is for the larger): that speaks for the displacement on the 16 x 16 grid; the
> largest von Mises stress changed by 11.7 % and is not judged

- **The second grid** has half the cells. That needs even counts, every point force on a vertex of the half grid, and at least 2
  cells left along a side (4 around a closed surface). Otherwise it has twice the cells, up to the limit of 200,000 triangles,
  and the summary gives the reason. When neither is possible the document is refused at `results.mesh_check`.
- **The results do not change.** They are those of the document's own grid, to the bit. With `failure` or a ply-discount study
  only the linear solve is repeated.
- **Two changes.** `displacement_change_with_rigid_motion` is the largest difference at the vertices both grids share, over the largest
  displacement. `displacement_change` is the same after each field's closest rigid motion has been taken out of it, so that a large
  motion does not hide the change of the deformation. The second can be far larger: a cantilever plate on 16 x 16 cells gives 1.4 %
  and 10.6 %, and its displacement is 0.5 % off. The 5 % limit is for the larger of the two.

| `verdict` | When | What it means |
|---|---|---|
| `speaks_for_displacement` | at most 5 % | it speaks for the *displacement* on the document's grid, and for nothing else |
| `not_shown` | above 5 %, up to 15 % | the grid is *not shown to be right*, with `W-MESH-CHANGE`. With the half grid the change is mostly the coarser grid's error, so the document's grid may still be good enough |
| `too_coarse` | above 15 % | the same warning; the grids are too coarse to judge: refine and check again |
| `rounding` | the largest displacement is below 1e-10 of what the loads would give | no displacement to compare, for example a flat laminate clamped in its plane and heated evenly; no warning |

- A warning names the next grid to try, with its estimated time and memory.
- **Stresses are not judged.** `von_mises_stress_change` is the change of the largest von Mises stress at the facet centroids, for
  isotropic sections. It settles more slowly than the displacement, and under a point force never: a clamped plate with a force at its
  centre changes by 4.3 % in displacement and 21 % in stress on 32 x 32 cells. Stresses and reserve factors of laminates are not
  compared.
- **The change is not the error.** It can be much smaller. On a sphere part with every cell diagonal in one direction the change
  from 8 to 16 cells was 9.9 % while the error at 8 cells was 101 %. Shell documents never build such a mesh; one given to
  `galerkin.shell` directly may be one.
- **Cost:** the half grid adds 12 to 24 % to the solve of a shell and 16 to 34 % to that of a plate (16 to 64 cells a side).
- **In the summary**, `mesh_check` also holds `displacement_change_limit` (0.05), `too_coarse_limit` (0.15) and, above the first, `next_step`: the next grid's `cells`
  with its estimated `seconds` and `megabytes`, or the `triangle_limit` it exceeds. The verdict `rounding` has `largest_displacement` (m) instead.
- **In Studio**, [Plates and shells](workspace.md#plates-and-shells) has the switch under **Grid cells** and shows the change, the
  verdict and the next grid after the run.

### Validation of the check

The gates were registered before the code (2026-12-23). e₁ and e₂ are the largest displacement errors of the coarser and the finer grid
of a pair, against a closed form or the same case at 64 cells, where 48 and 64 cells must agree within 0.5 %. The cases are clamped
and half-loaded cylinders, a line load on a free edge, the pinched hemisphere, a hyperbolic paraboloid, a roof, clamped and simply
supported plates and two laminates, at 8 → 16 and 16 → 32 cells and R/h = 25, 100, 400.

| | Gate | Result |
|---|---|---|
| G1 | of the pairs with e₁ > 10 %, at least 95 % change by more than 5 %; all with e₁ > 20 % | 10 of 10; 4 of 4. **Not judged**: fewer than the 20 pairs registered |
| G2 | of the pairs with e₁ < 5 %, at most 10 % change by more than 5 % | 0 of 18. **Not judged**, as G1 |
| G3 | of the pairs that change by at most 5 %, none has e₂ > 10 % and at least 95 % have e₂ < 5 % | none; 19 of 19, the largest e₂ 2.5 %. **Not judged**, as G1 |
| report | the eight combinations dropped because 48 and 64 cells differ by 0.5 to 4.4 % (16 pairs) counted as well | G1 25 of 25 and 16 of 16; G2 and G3 unchanged |
| G4, G5 | a rigid motion 1000 times the deformation; rotation, shift and mm: the change agrees to 1e-6 | met |
| G6 | arrays of the seven shipped plate and shell examples against the version before, SHA-256; the same with the check on and off | equal; the summaries differ by the note on curved shells only |
| G7 | the reported change against that of two documents run separately | within 1e-12 |
| G8 | choice of the second grid and its refusals | met |
| report | after an independent review: the verdicts by the larger of the two changes, over all 48 pairs | G1 to G3 as above, `displacement_change` is the larger in every pair; largest e₂ 2.5 % up to a change of 5 %, 8.6 % from 5 to 15 %; above 15 % (17 pairs) e₂ is 1.0 % and more, so a finer grid that is right can still be called too coarse |

The limit of 5 % comes from 60 earlier pairs, in which every error above 10 % changed the result by at least 8.1 % and no error below
5 % changed it by more than 3.1 %. Tests: `tests/simcase/test_mechanics_mesh_check.py`, about 23 s; the pairs of G1 to G3 were run by hand.

## Validation

Criteria were registered before the implementation (2026-12-22, amended the same day before any result). Tests:
`tests/simcase/test_mechanics_shell.py` (46 tests, about 70 s at one thread).

| | Check | Criterion | Measured |
|---|---|---|---|
| I1 | each example (Mindlin plate, laminated plate, shell, laminated shell) against the engine called by the test with its own mesh, surface map, plies, supports and loads | SHA-256 of every result array equal | equal, all four |
| V1 | Scordelis–Lo roof at 32 × 32: vertical displacement at the free-edge midpoint against 0.3024 (T. Belytschko et al., *Comput. Methods Appl. Mech. Engrg.* 51 (1985) 221–258) | ≤ 2e-2 | 0.30139, 3.3e-3 |
| V1 (report) | the same roof built with the angle as parameter (as the engine's test) | not asserted | vertices within 2.3e-13 m; midpoint displacement within 4.5e-11 m |
| V2 | [45/−45], E2 = 1 MPa, E1 = 25 E2, h = 0.1, clamped and held in plane, 1 Pa, 64 × 64, against the stored values of an independent scikit-fem model (the engine's [test](../galerkin/laminated_plate.md#validation)) | w ≤ 5e-3, u ≤ 1e-2 of the largest stored value | w 1.1e-3, u 7.6e-4 |
| V3 | the summary's A, B, D of [0/90] graphite/epoxy against D. Roylance's printed values (*Laminated Composite Plates*, MIT 3.11 notes, 2000) | half a unit of the last printed digit | within 0.97 of it |
| I2 | the isotropic plate and the laminated panel written all in metres against all in millimetres (geometry, plate thickness, ply thickness and radius) | ≤ 1e-10 | 0 (identical) |
| post hoc | a one-ply isotropic laminate with a temperature gradient, in mm, against the engine called directly (added after an injected error in the isotropic-ply path went uncaught: no example used an isotropic ply) | SHA-256 equal | equal |
| R | the refusals above, before any solve; an off-grid point force and an unsupported plate | one error each, its code and path | met |
| S | `simcase fix` writes `"0.25mm"` as `"0.25 mm"`; `simcase explain` lists the plies, the surface radius, the orthotropic record and the material axis in SI; the saved arrays equal the result's | | met |

The same tests pass with the Haswell and SkylakeX OpenBLAS kernels (one thread).

## Limitations

- Rectangles only: a plate is its rectangle, a shell the image of its rectangle on a plane, a cylinder about x or a
  sphere. Non-rectangular plates, shells from 3D geometry and branched shells are not documents.
- Uniform pressure, traction and temperatures; point forces at grid vertices. No prescribed displacements or
  rotations, no non-uniform (callable) loads, no dynamics, buckling or geometric nonlinearity.
  Ply stresses are not saved; `failure` gives [reserve factors, plies and modes](mechanics_laminate.md).
- One section for the whole plate or shell.
- The engines' own limits apply: flat facets need small facet angles in bending boundary layers, coarse meshes of
  very thin bending-dominated shells lock, and rounding grows like (span/thickness)²
  ([shells](../galerkin/shell.md#limits), [laminated plates](../galerkin/laminated_plate.md#limits)).
