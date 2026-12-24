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
    "held": {"left": ["uy", "uz"], "right": ["ux", "ry", "rz"], "bottom": ["uy", "rx", "rz"]},
    "accept": {"W-SMALL-STRAIN": "a linear benchmark: its deflection is 1.2 thicknesses, and a finite-deformation model gives 0.843 of it"}}}
}
```

This is `examples/simcase/shell_scordelis_lo_roof.json`: a quarter of the Scordelis–Lo roof (radius 25 m, half length
25 m, the arc of 40° written as its length R θ), a rigid diaphragm at the end (`left`), symmetry at the middle
(`right`) and along the crown (`bottom`); the edge `top` is free. It is a linear benchmark: its deflection is 1.2 thicknesses, large
deformation gives 0.84 of it, and the run reports that as [`W-SMALL-STRAIN`](mechanics_elasticity3d.md#small-strain-theory), which the
document accepts. The other examples are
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
| `temperature_change`, `temperature_gradient` | both, layers only | K at the mid-surface and K/m through the thickness, uniform; every ply material must give `linear_expansion_coefficient` (0 for a ply that does not expand) |
| `accept` | plate | `{"W-PLATE-MESH": "reason"}`: acknowledges [the mesh warning](#plates-estimated-in-every-run) |
| `supports` | plate, required | `{side: "clamped" \| "simply_supported" \| "simply_supported_soft"}` |
| `membrane_supports` | plate, layers only | `{side: "fixed" \| "normal" \| "tangential"}`: the in-plane displacement |
| `surface` | shell, required | `{"type": "plane"}`, `{"type": "cylinder", "radius": R}` or `{"type": "sphere", "radius": R}`; the last two take `"closed": true` (below) |
| `material_axis` | shell, layers only (required there) | `[x, y, z]`, global: projected on each facet it is the fibre angle zero |
| `traction` | shell | `[x, y, z]` Pa per unit mid-surface area, global (self-weight, snow) |
| `held` | shell, required | `{side: ["clamped"] or components}`, components of ux, uy, uz, rx, ry, rz (global axes), held at zero on every vertex and edge midpoint of the side; or an object with values, `{"ux": "0.1 mm", "ry": "0.5 deg"}`, which leaves the components it does not name free. **The run does not check that the values are small**: the theory is linear, so keep rotations below about 0.1 rad (6 deg) and deflections below about half the thickness |
| `accept` | both | `{"W-SMALL-STRAIN": "reason"}`: acknowledges the warning of [small-strain theory](mechanics_elasticity3d.md#small-strain-theory) |
| `laminate`, `failure` | both | a laminate named in `materials`, and a failure criterion: [laminates](mechanics_laminate.md) |
| `mesh.cell_diagonals` | plate | `"one_direction"` (absent) or `"alternating"`: how the grid cells are cut into triangles, see [the plate's grid](#the-plates-grid) |
| `materials.<m>` | layers | an isotropic ply (`youngs_modulus`, `poisson_ratio`, optional `linear_expansion_coefficient`) or `orthotropic` |
| `materials.<m>.orthotropic` | layers | `{"youngs_modulus": [E1, E2], "poisson_ratio": ν12, "shear_modulus": [G12, G13, G23], "linear_expansion_coefficient": [α1, α2]}` (the last optional) |

The surfaces map the parameters (u along x, v along y, both lengths) to space: a plane (u, v, 0); a cylinder about x,
(u, R sin(v/R), R cos(v/R)), v the arc length from +z; a sphere, θ = u/R the colatitude and φ = v/R the longitude,
(R sin θ cos φ, R sin θ sin φ, R cos θ). An isotropic section takes no `materials` (as every rectangle document,
whose material is on the physics entry); the materials of a laminate are its plies. `orthotropic` is read by the
plate and shell types, with the counts above, and by the [3D solids](mechanics_thermoelastic3d.md#orthotropic-materials), with three values
of each; any other physics refuses it by name.

**A closed cylinder or sphere**: give the surface `"closed": true` and `ymin`, `ymax` about −πR and πR. Each may be off by
1 % of πR (3.14 for R = 1 m will do) and is then taken as exact, and the seam is joined:

```json
"geometry": {"length_unit": "m", "domain": {"xmin": 0, "xmax": 2, "ymin": -3.14, "ymax": 3.14}},
"surface": {"type": "cylinder", "radius": "1 m", "closed": true}
```

Without `closed`, the ends must be ±πR to the picometre or to twelve digits (±3.14159265359 m, ±3141.59265359 mm). Fewer digits would leave a
gap and solve a slit tube, so a gap below 1/1000 of the circumference is refused. For a slit tube leave a wider gap. The
summary's `mesh.closed` is `true` when the seam was joined, and absent otherwise. `held` on `bottom` or `top` of a closed
surface holds the seam line.

**A sphere's poles** are at `xmin` = 0 and `xmax` = πR, written to the picometre or to twelve digits; `closed` is about the seam only.
Short of a pole the shell keeps a hole there, which is solved as you wrote it. A hole of radius below R/1000 is refused, with the
number that reaches the pole: its triangles get so thin that rounding spoils the static answer below 1e-8 R and stops the
eigensolver of the [modes and buckling types](mechanics_shell_modes.md) below about 1e-5 R. The limit keeps a hundred times that
distance.

Refused before any solve, each with one error diagnostic:
- in the section: `layers` together with `thickness`, `youngs_modulus` or `poisson_ratio`, or an empty `layers`; no
  section; a ply whose material is unknown, gives neither isotropic properties nor `orthotropic`, or gives both; an
  orthotropic record with the wrong counts, or one galerkin's `OrthotropicPly` refuses (its message, for example
  ν12² E2/E1 ≥ 1);
- in the loads and supports: temperatures or `membrane_supports` without layers; a
  temperature other than 0 on a ply whose material gives no `linear_expansion_coefficient` (`E-PROPERTY-MISSING`; write 0 for a ply that
  does not expand); an unknown side or component;
  `held` entries that repeat a component or mix `"clamped"` with components, an empty object, or two
  sides that give a component different values at their common corner; a point force not at a mesh vertex
  (within 1e-9 of the domain's size), or two at one vertex; a surface without its radius, a plane with one, or a
  parameter range beyond the surface (a cylinder's v outside ±πR, a sphere's u outside [0, πR]) or almost closed;
  `material_axis`
  on an isotropic shell, or a laminated shell without it;
- other keys: the other type's keys (`supports` on shells, `held`, `traction`, `surface` on plates),
  `element_order`, `prescribed_displacement`, `body_force_density`, `frequency`; a mesh key other than
  `subdivision_count` and, on plates, `cell_diagonals`.

Supports that leave a rigid motion free are refused by the engine; the message comes back as `E-CONTRACT` at the
physics entry.

## The plate's grid

Each cell of a `mechanics.plate2d` grid is cut into two triangles, all along the same diagonal by default. With
`"mesh": {"subdivision_count": [16, 16], "cell_diagonals": "alternating"}` neighbouring cells use opposite diagonals, as the grids
of shells and of the [modes and buckling types](mechanics_shell_modes.md) always do (they refuse the key).

- **What it changes:** a mirrored load gives the mirrored answer when the numbers of cells are even. With one direction it does not quite.
- **What it does not change:** it is not more accurate in general. Below, the two are within 7 % of each other's error for the
  isotropic plates, and the alternating grid is the less accurate one for the [45/−45] laminate.

The default stays as it was, so documents without the key give the same results, to the bit. The cases of this table were fixed before any of its
values was computed (2026-12-23). Relative errors for 8, 16, 32 and 64 cells along each side:

| Case | Reference | One direction | Alternating |
|---|---|---|---|
| T1 simply supported, uniform pressure, h/a = 0.01, centre | Mindlin Navier series | 2.0e-2, 5.2e-3, 1.3e-3, 3.3e-4 | 2.0e-2, 5.3e-3, 1.3e-3, 3.3e-4 |
| T2 clamped, uniform pressure, h/a = 0.1, centre | Legendre Ritz solution | 1.02e-1, 2.9e-2, 7.8e-3, 2.0e-3 | 9.7e-2, 2.9e-2, 7.8e-3, 2.0e-3 |
| T3 clamped [45/−45], uniform pressure, deflection | stored scikit-fem values | 4.9e-2, 1.5e-2, 4.2e-3, 1.1e-3 | 5.7e-2, 2.0e-2, 5.9e-3, 1.6e-3 |
| T3, in-plane displacement | same | 5.7e-2, 1.2e-2, 3.0e-3, 7.6e-4 | 1.1e-1, 1.5e-2, 3.2e-3, 7.8e-4 |
| T4 simply supported, a point force at (1/4, 1/4) or (3/4, 1/4) | each other's mirror image | 3.4e-2, 9.7e-3, 2.6e-3, 6.5e-4 | ≤ 5e-14 |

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

`reaction_force_total` is the total force that the supports exert. For shells the summary also gives `supports`: the force and
the moment about the origin for each held side. The array `reaction_force` holds the vertices only, so on a shell its sum is
[less than that](../galerkin/shell.md#results). A run whose supports and loads differ by more than 1e-6 of their size warns
`W-FORCE-BALANCE`.

The summary adds the engine function, the mesh counts, the strain energy, the largest displacement, the summed
reaction, `rounding_error_estimate` (what rounding still leaves in the deflection and rotation, as a part of them:
[plates](../galerkin/mindlin_plate.md#solving-and-rounding)) and, for a laminate, the plies and the laminate's A, B, D and A_s (`galerkin.laminated_plate.laminate_stiffness`).

## Is the mesh fine enough?

### Plates: estimated in every run

A plate's answer is too soft on a coarse mesh, and most of all on cells that are much longer than wide: a strip whose cells were
14 times as long as wide came out 41 % too flexible. `mechanics.plate2d` and the plate types of
[modes and buckling](mechanics_shell_modes.md) estimate that error from the solution, without solving again, and warn `W-PLATE-MESH`
when it is above 3 % of the deflection or the moments, or 2.5 % of a frequency or load factor. The message says how far off which
value is and gives a
`mesh.subdivision_count` that is enough; finding that count solves finer meshes, only when there is something to warn about. The search
stops when it would take more than about 10 s; the count is then an extrapolation, and the message says that it was not solved.
Results do not change, `--strict` stops at the warning and `accept` lets it through.

- **What is estimated:** the element takes the shear strain from the rotation's edge averages and the deflection as linear on a
  triangle; what these two leave out, times the shear force and the load, is the error of the load's work. A further term is the layer
  along free edges of a thick plate that the mesh does not resolve. For the largest deflection the check adds how far its peak lies
  between the vertices, and for the moments what their values at the centroids lose.
- **What it stands for:** the largest deflection, and the bending moments over the whole plate (the root of the integral of their
  squares). It says nothing about the peak moment at a corner
  or under a point force, which grows with every finer mesh, or about large deflections.
- **Point forces:** beside a point force the curvature grows without end and the estimate above sees only part of what the mesh loses. For a clamped
  square with a force at its centre on 8 × 8 cells it said 5.3 % where the deflection was 14 % too high. When what may be lost there reaches the limit, the plate is
  solved once more on twice the cells; the change may add a warning and gives its number, but takes none back. Otherwise nothing is solved again. The number is now 0.94 of the true error in the
  middle case, where it was 0.59. A plate that needs no warning took twice the time of its own solve more in the middle case, six times at most.
- **Registered criteria not met, point forces:** on 110 new plates with one to three point forces it missed 1 of 51 that were more than 5 % off (by 5.5 %; the registered limit is none), because the second solve
  took back a warning; it no longer can, and on 58 further new plates it missed none of 34 and warned about 1 of 11 good ones. The advised count left 4 of 58 more than 2 % off, by 3.6 to 15 %: plates 6 to 12 thicknesses wide, whose advised
  cells are much smaller than the thickness, where the deflection under the force keeps growing. None of the 19 good plates among the 110 was warned about.
- **Point forces on thick plates:** a plate that shears has no finite deflection under a point force. Once the cells are as small as the thickness, each halving
  adds P ln 2/(2π S), S the shear stiffness, twice that on a free side. When this is more than 3 % of the largest deflection the warning says so; no mesh removes it. Read the deflection away
  from the force, or acknowledge the warning.
- **How well it does:** on random plates that were not used to choose the rule, all 188 whose answer was more than 5 % off were warned about, and none of the 171 that
  were within 1 %. Without a warning the largest error left was 3.4 % (static), 2.5 % (frequencies) and 2.3 % (load factors). The advised
  count gave values within 2 % and no further warning for all but one of 243 plates, whose deflection was 2.2 % off; in an earlier set one
  plate, its peak beside the thin layer of a free edge, was left 3.3 % off. A thicker plate with free edges deserves a second look with a finer mesh.
- **Registered criteria not met:** set before measuring: no miss above 5 %, at most 2 % false warnings, advised counts within 2 %. The first rule
  missed 1 of 66 static plates with mixed supports and 1 of 50 frequency documents, warned about 2 of 22 good plates and advised too little for
  2 of 85. The rule was changed after seeing this, and once more after new plates (1 of 55 missed, 3 of 72 counts short); the numbers above are the
  last rule's on further new plates, where the advised count still fell short once. 54 plates whose reference had not settled were left out.
- **What a review found:** one frequency or load factor may be off by the difference of two parts that cancel. An unsymmetric [30/−30/90] plate on 4 × 14 cells
  had a load factor 10.7 % too high without a word, and one on 4 × 18 cells was said to be off by up to 21 % when it was off by 0.7 %.
  A second review solved 260 more random plates: 3 of 43 that were more than 5 % off were missed (5.1 to 6.4 %; two static, one frequency), none of 41 that were
  within 1 % was warned about, and the advised count left 2 of 79 more than 2 % off. For two thick orthotropic plates (thickness 1/4 of the side) that buckle in shear it left 6.6 % and 7.7 %, without
  a further word; twice that count in each direction is worth a solve there.
- **With temperatures:** the estimate is less sure, because the parts of the deflection from the load and from the temperature may cancel. Of 43 laminates with a
  temperature change or gradient that were more than 5 % off it missed 5 (by up to 13 %), it warned about 2 of 3 that were right within 1 %, and the advised
  count left 3 of 40 between 2.0 and 3.1 % off. The registered criteria were not met here. Solve such a plate again on twice the cells.
- **Not for curved shells.** Their error comes from the flat facets and from edge layers, which the estimate does not see: of 40 curved shells
  that were more than 5 % off it missed 27. For those use the check below.

### A second grid: `results.mesh_check`

For a curved shell one mesh cannot tell. On a coarse mesh of a thin curved shell the displacement can be wrong by tens of per cent and look smooth.
`"results": {"mesh_check": true}` solves the document a second time on another grid and reports how much the displacement
**changed**. It is off by default; a curved shell that runs without it says so in the summary and the log.
In 326 random curved shells it passed over none that was more than 5 % off and doubted none that was within 1 %
([below](#validation-of-the-check)). In 60 further shells it passed over one of the 15 that were more than 5 % off: 5.7 %, with a change of 4.4 %, just under the limit.

```json
"results": {"mesh_check": true}
```

> between 8 x 8 and 16 x 16 cells the displacement changed by 2.11 % of its largest value after the closest rigid motion is taken
> out, and by 0.918 % with it left in (the 5 % limit is for the larger), and the size of the stresses over the whole structure by
> 0.116 % (limit 5 %): that speaks for the displacement on the 16 x 16 grid; the largest von Mises stress changed by 11.7 % and is
> not judged

- **The second grid** has half the cells. That needs even counts, every point force on a vertex of the half grid, and at least 2
  cells left along a side (4 around a closed surface). Otherwise it has twice the cells, up to the limit of 200,000 triangles,
  and the summary gives the reason. When neither is possible the document is refused at `results.mesh_check`.
- **The results do not change.** They are those of the document's own grid, to the bit. With `failure` or a ply-discount study
  only the linear solve is repeated.
- **The size of the stresses** is compared too: the root of the integral of the squared stresses N/h ± 6 M/h² of both faces over the whole structure
  (`stress_size_change`; limit 5 % against the half grid, 2 % against twice the cells).
- **After a large change twice the cells decide.** When either change is above its limit the document is solved on twice the cells
  too. Its own grid counts as fine enough when the largest displacement and the size of the stresses there differ by at most 2 %. Otherwise the warning gives a
  `mesh.subdivision_count` that is enough. These solves take at most 20,000 triangles: from 5,000 on the two sides are doubled one after the
  other, and above 10,000 only the first comparison is made.
- **Two changes.** `displacement_change_with_rigid_motion` is the largest difference at the vertices both grids share, over the largest
  displacement. `displacement_change` is the same after each field's closest rigid motion has been taken out of it, so that a large
  motion does not hide the change of the deformation. The second can be far larger: a cantilever plate on 16 x 16 cells gives 1.4 %
  and 10.6 %, and its displacement is 0.5 % off. The 5 % limit is for the larger of the two.

| `verdict` | When | What it means |
|---|---|---|
| `speaks_for_displacement` | at most 5 % and the size of the stresses within its limit, or at most 2 % against twice the cells | it speaks for the *displacement* on the document's grid, and for nothing else |
| `too_coarse` | more than 2 % against twice the cells | the document's grid is too coarse, with `W-MESH-CHANGE` and a grid that is enough |
| `not_shown` | above a limit, the displacement by up to 15 %, and too large to decide | the grid is *not shown to be right*, with the same warning. With the half grid the change is mostly the coarser grid's error, so the document's grid may still be good enough |
| `too_coarse` | above 15 %, and too large to decide | the same warning; the grids are too coarse to judge: refine and check again |
| `not_compared` | the second grid would take more than 10 minutes, or its solve failed, for example for want of memory; the statement says which | nothing was compared, with the same warning |
| `rounding` | the largest displacement is below 1e-10 of what the loads would give | no displacement to compare, for example a flat laminate clamped in its plane and heated evenly; no warning |

- A warning names the next grid to try, with its estimated time and memory, or says that its solve would take more than 32 GB and names no grid to try. The 32 GB is a chosen number, not a measured one: more than most desktops have.
- **The named grid can differ from one machine or run to another**, since the time the search may take depends on how fast the solves are (the same document
  got 100 × 80 and 110 × 88 cells). The verdict does not depend on it, up to the 10-minute limit.
- **A point force on a shell:** as on a [thick plate](#plates-estimated-in-every-run), the deflection right under it has no finite value and grows slowly with every finer mesh. Read the
  displacement away from the force.
- **The largest stress is not judged.** `von_mises_stress_change` is the change of the largest von Mises stress at the facet centroids, for
  isotropic sections. It settles more slowly than the displacement, and under a point force never: a clamped plate with a force at its
  centre changes by 4.3 % in displacement and 21 % in stress on 32 x 32 cells. Stresses and reserve factors of laminates are not
  compared.
- **The change is not the error.** It can be much smaller. On a sphere part with every cell diagonal in one direction the change
  from 8 to 16 cells was 9.9 % while the error at 8 cells was 101 %. Shell documents never build such a mesh; one given to
  `galerkin.shell` directly may be one.
- **Cost:** the half grid adds 12 to 24 % to the solve of a shell and 16 to 34 % to that of a plate (16 to 64 cells a side). A document whose
  grids differ by more than the limits costs a solve on four times the triangles, about six times its own, which decides and is made whatever it takes up to 10 minutes.
- **The search for a grid that is enough has a time limit.** For a document that is found too coarse the check solves finer grids, up to 20,000 triangles, only while it
  expects to stay within 2 s in all, or 20 times the document's own solve if that is longer. Where it stops, the grid it names is extrapolated from the squared cell
  size, the message says so and `next_step.tried` is `false`: check again on that grid. On 360 random shells of up to 1,400 triangles the 192 that were too coarse took 1 s more in the
  middle case, 6 times the solve itself, and 14 s at most; without the limit it was 42 times in the middle case. The verdicts are the same. Of the named grids that were solved to
  test them, none of 13 that the search had solved and 5 of 139 extrapolated ones were more than 2 % off, by 3.2 % at most; the limits set before measuring were 10 % of them and 5 %.
- **Long solves are announced.** Before a solve that takes 5 s or more the run prints how long it will take, estimated from the solves made so far, and
  before the decision the most it can take in all. The estimate was 0.6 to 4.5 times the real time of four examples. A solve that would take more than 10 minutes is
  not made: with the half grid done, the verdict is that of the first comparison, and without a second grid it is `not_compared`. Both warn `W-MESH-CHANGE` and give the time.
  The limit is on time alone: memory is not estimated here. A shell of 100 × 100 cells took 2.9 GB, and twice the cells of a large document may need more than the machine has.
- Studio does not show the check yet and refuses a document that asks for it.

### Validation of the check

The rule with twice the cells was registered on 2026-12-24 and measured once on 300 random documents: tubes, spheres with a hole at the pole, clamped
cylinder and sphere patches, roofs, and cylinders that are pulled or pinched; R/h 20 to 1000, 4 to 26 cells a side, a quarter of them with two plies. The
reference is extrapolated from 3 and 6 times the cells, so it does not show what is wrong with the element itself; 30 documents where it had
not settled within 1 % were left out, and the check warned about all of them.

At first only the displacement was compared with the half grid. Counting the size of the stresses too, that passed over 4 of the 90 documents where either was
more than 5 % off. The size of the stresses was then added to the first comparison (post hoc): 0 of 90. Because that change was made after the 300
were seen, the finished check was measured once more on 60 new documents, given beside them (4 left out, all warned about).

| Gate | Result |
|---|---|
| none that is more than 5 % off is passed over | met: 0 of 77; new documents 0 of 17 |
| at most 1 % of those within 1 % are doubted | met: 0 of 64; new documents 0 of 8 |
| largest error of the displacement left without a warning | 3.5 %; new documents 2.7 % |
| the grid of the warning, solved: within 2 % in the displacement and the size of the stresses | 300: 0 of 133 worse; new documents: **registered, not met, 1 of 32**: 2.005 % in the displacement, where the reference itself still moved by 1 % |
| the first comparison alone, with its 5 % | misses none; doubts 12 of the 23 that were within 1 % and have a half grid |

The gates of the first version, with the half grid alone, were:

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
`tests/simcase/test_mechanics_shell.py` (55 tests, about 80 s at one thread).

| | Check | Criterion | Measured |
|---|---|---|---|
| I1 | each example (Mindlin plate, laminated plate, shell, laminated shell) against the engine called by the test with its own mesh, surface map, plies, supports and loads | SHA-256 of every result array equal | equal, all four |
| V1 | Scordelis–Lo roof at 32 × 32: vertical displacement at the free-edge midpoint against 0.3024 (T. Belytschko et al., *Comput. Methods Appl. Mech. Engrg.* 51 (1985) 221–258) | ≤ 2e-2 | 0.30139, 3.3e-3 |
| V1 (report) | the same roof built with the angle as parameter (as the engine's test) | not asserted | vertices within 2.3e-13 m; midpoint displacement within 4.5e-11 m |
| V2 | [45/−45], E2 = 1 MPa, E1 = 25 E2, h = 0.1, clamped and held in plane, 1 Pa, 64 × 64, against the stored values of an independent scikit-fem model (the engine's [test](../galerkin/laminated_plate.md#validation)) | w ≤ 5e-3, u ≤ 1e-2 of the largest stored value | w 1.1e-3, u 7.6e-4 |
| V3 | the summary's A, B, D of [0/90] graphite/epoxy against D. Roylance's printed values (*Laminated Composite Plates*, MIT 3.11 notes, 2000) | half a unit of the last printed digit | within 0.97 of it |
| I2 | the isotropic plate and the laminated panel written all in metres against all in millimetres (geometry, plate thickness, ply thickness and radius) | ≤ 1e-10 | 0 (identical) |
| post hoc | a one-ply isotropic laminate with a temperature gradient, in mm, against the engine called directly (added after an injected error in the isotropic-ply path went uncaught: no example used an isotropic ply) | SHA-256 equal | equal |
| P9 | values on held sides against the engine call; degrees against radians | SHA-256 equal; 1e-9 | met |
| R | the refusals above, before any solve; an off-grid point force and an unsupported plate | one error each, its code and path | met |
| S | `simcase fix` writes `"0.25mm"` as `"0.25 mm"`; `simcase explain` lists the plies, the surface radius, the orthotropic record and the material axis in SI; the saved arrays equal the result's | | met |
| K1, K2 | `"closed": true` with 3.14, 3.1416, 3.142 and 3.14159265359, cylinder and sphere (the cylinder also in the [modes and buckling types](mechanics_shell_modes.md)), against the exact circumference and the engine on it | SHA-256 equal | equal |
| K3 | R = 1 nm, 1 mm, 1 km against 1 m | ≤ 1e-9 | met |
| K5 | `closed` on a plane, an end more than 1 % off, one closed end, `"closed": false` almost closed | refused, code and path | met |
| post hoc, poles | a sphere that stops 1e-9 m to 0.9 mm short of a pole or runs past it (R = 1 m); circumferences rounded to twelve digits, R = 1 nm to 1 km, tube and sphere | refused, with the number to write; joined | met |
| post hoc, seam | circumferences written to the picometre, R = 1 nm to 1 m, against the engine on an exactly closed cylinder | joined; 1e-9 | met |
| D1 | plates with `cell_diagonals` absent and `"one_direction"` | SHA-256 equal, and equal to the engine on its one-direction grid | equal |
| D2 | `"alternating"` against the engine on an alternating grid built in the test | SHA-256 equal | equal |
| D3 | T1 and T2 of [the table](#the-plates-grid), alternating | 5e-3 at 64 cells, order ≥ 1.8 | 3.3e-4 and 2.0e-3; T1 1.94 to 2.00; T2 1.89 and 1.95 from 16 cells on. **Registered, not met: order 1.75 for T2 from 8 to 16 cells.** The coarsest grid is not in the asymptotic range yet: the order rises with each refinement, and the default grid does the same (1.80, 1.91, 1.95) |
| D4 | T3 at 64 cells, alternating | w ≤ 5e-3, u ≤ 1e-2 | 1.6e-3, 7.8e-4 |
| D5 | T4, alternating, even numbers of cells | ≤ 1e-9 | ≤ 5e-14 |
| D7 | an unknown value; the key in any other type | refused, code and path | met |

D1 to D7: `tests/simcase/test_plate_cell_diagonals.py`, about 14 s; T3 at 32 and 64 and T4 at 64 cells run only with
`OPENPHYSICS_PLATE_SHELL_FULL=1` (not in CI; last run by hand on Linux, 2026-12-23).

Before 2026-12-23 an almost closed surface was solved as a slit one without a word. A clamped cylinder (R = 1 m, 2 m long, 20 mm
thick, 12 × 32 cells) written with ±3.14159265 m deflected 75 times as much under a sideways traction and 917 times
under pressure as the closed one; a sphere under the traction, 13 times. A sphere whose `xmax` was 3.1415926535 m deflected
up to 730 times as much as it should.

The same tests pass with the Haswell and SkylakeX OpenBLAS kernels (one thread).

## Limitations

- Rectangles only: a plate is its rectangle, a shell the image of its rectangle on a plane, a cylinder about x or a
  sphere. Non-rectangular plates, shells from 3D geometry and branched shells are not documents.
- Uniform pressure, traction and temperatures; point forces at grid vertices. Values on a shell's held sides are
  uniform, and Studio does not open such a document; plates take none. No non-uniform (callable) loads, no geometric nonlinearity.
Natural frequencies and linear buckling are
  [their own types](mechanics_shell_modes.md).
  Ply stresses are not saved; `failure` gives [reserve factors, plies and modes](mechanics_laminate.md).
- One section for the whole plate or shell.
- A coarse grid on a thin curved shell can be wrong by tens of per cent without a warning. Run the document again with twice
  the `subdivision_count` in both directions and compare ([measured errors](../galerkin/shell.md#how-large-the-facet-error-can-be)).
- By default a plate's grid has all its cell diagonals in one direction ([the plate's grid](#the-plates-grid)), so on a coarse mesh a mirrored load does not give exactly the
  mirrored result. The effect falls with refinement. It is largest in shear: the engine's shear
  [buckling loads](../galerkin/plate_shell_buckling.md#limits) of the two signs differ by 12 to 15 % at 16 × 16
  cells. A shell on a plane has alternating diagonals.
- The engines' own limits apply: flat facets need small facet angles in bending boundary layers, coarse meshes of
  very thin bending-dominated shells lock, and rounding grows like (span/thickness)²
  ([shells](../galerkin/shell.md#limits), [laminated plates](../galerkin/laminated_plate.md#limits)).
