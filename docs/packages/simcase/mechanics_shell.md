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

## A shelf: the supports decide the answer

`plate_mindlin_square.json` holds its plate rigidly along all four sides, like a cover welded to a frame. **A shelf is not held like
that.** Name in `supports` only the sides that are held; a side without a name is free. The example
[`plate_shelf_two_supports.json`](../../../examples/simcase/plate_shelf_two_supports.json) is a pine board of 800 × 250 × 18 mm
that lies on something at its two short ends and carries 20 kg spread over it (20 kg × 9.81 N/kg over 0.8 m × 0.25 m is 981 Pa):

```sh
python -m simcase example plate_shelf_two_supports -o shelf.json
python -m simcase run shelf.json
```

**Side names are those of the drawing seen from above:** `left` and `right` are the two short ends, `bottom` and `top` the long front
and back. `bottom` is not the underside. The board on its front and back instead sags by 0.012 mm, a hundredth. The run prints
the length of each pair, and the load: `gauge_pressure 981 Pa over 0.2 m^2 = 196.2 N, the weight of 20.01 kg`. Work the pressure
out again when you change the size.

The same board with other supports, w being the load per metre of length:

| How it is held | `supports` | Sags by | By hand | Largest stress | By hand |
|---|---|---:|---|---:|---|
| lies on two brackets or battens | `{"left": "simply_supported", "right": "simply_supported"}` | 1.21 mm | 5 w L⁴ / (384 E I) = 1.20 mm | 1.46 MPa | 1.45 MPa |
| both ends built into the wall | `{"left": "clamped", "right": "clamped"}` | 0.24 mm | w L⁴ / (384 E I) = 0.24 mm | 0.88 MPa | 0.97 MPa |
| one end built in, the other in the air | `{"left": "clamped"}` | 11.1 mm | w L⁴ / (8 E I) = 11.5 mm | 5.8 MPa | 5.8 MPa |
| held on two ends and along the back | the first and `"top": "simply_supported"` | 0.31 mm | | 0.60 MPa | |
| rigid along all four sides | all four `"clamped"` | 0.002 mm | | 0.08 MPa | |

- **`simply_supported`** holds the side up and lets it turn; **`clamped`** also keeps it from turning. Screws through a thin
  bracket hold little against turning: take `simply_supported` when you do not know, which gives the larger sag.
- The run prints the deflection as a size, without its direction. A pressure above 0 pushes down.
- **A supported side cannot lift off.** With the back held too, the two back corners are held down, as by
  screws. A board that only lies there lifts at those corners and sags more.
- `W-PLATE-THICK` comes when the board is thicker than half the length between its held sides, which is mostly a thickness or a
  rectangle in the wrong unit. It finds a factor of 100 or 1000 (cm or mm for m), not one of 10 (mm for cm). Shells and
  `mechanics.plate_modes2d` are not checked.
- **How far off a thick plate of one material is.** The limit of 0.5 and the bound of 10 % were set before measuring, and the bound is registered,
  not met: of 200 random plates below the limit, on four supported sides under a sine load, one was 16 % off exact 3D elasticity
  (thickness 0.486 of the span, Poisson's ratio 0.446). The other 199 were within 10 %. In an independent sample 3 of 299 plates below
  the limit were 10.6 to 11.5 % off in the deflection of the middle surface, all too soft (thickness 0.44 to 0.46 of the span, Poisson's ratio 0.42 to 0.49).
  From a thickness equal to the span on, all of 200 were 18 % or more off; between the two, 0.5 to 0.6 of the span, up to 13 %. On
  a thick plate it matters which surface you mean: at 0.4 to 0.5 of the span the underside was 7 to 38 % off. Solve a plate near the limit as a body, with `mechanics.elasticity3d`.

### A sandwich panel: its shear stiffness

**With a soft core between stiff faces the core takes the shear.** A document with `layers` takes the shear stiffness from the
[equilibrium of its layers](mechanics_laminate.md#soft-cores-the-shear-stiffness-of-the-layers), so there is nothing to give. Until version 0.0.2 the default was 5/6 of the layers' summed
stiffness, and such panels came out several times too stiff. A panel of 1 m × 1 m, 1 mm aluminium on both sides of 30 mm foam, simply supported on four sides under 1 kPa:

| Core | Deflection | With `shear_correction_factor` 5/6 |
|---|---:|---:|
| foam of 70 MPa | 0.193 mm | 0.109 mm |
| foam of 20 MPa | 0.406 mm | 0.109 mm |

An exact 3D solution gives 0.192 and 0.406 mm. By hand, for a panel, the same comes from k = G_c d² / t_c ÷ (sum of G t over all plies), 0.0161 and 0.00466 here, with
G = E / (2 (1 + ν)) of a ply, t its thickness, G_c and t_c those of the core, d the distance between the middles of the faces.
**A core that is softer still leaves plate theory**: each face bends on its own, and the panel comes out too soft, in the worst cases many times. `W-LAYER-SHEAR` tells that and
names the 3D document to use. It is good to about 5 % while 2 E_f t_f³ / (12 (1 − ν²)) · (π²/a² + π²/b²) is below 0.04 G_c d² / t_c, for faces of E_f and t_f on a panel a × b.

## Keys

| Key | Type | Meaning |
|---|---|---|
| `youngs_modulus`, `poisson_ratio`, `thickness` | both | an isotropic section, on the physics entry (no `layers`) |
| `layers` | both | `[{"material": m, "thickness": t, "rotation": θ}]`, plies bottom to top; θ (absent 0) from x (plates) or from the projected `material_axis` (shells) |
| `shear_correction_factor` | both | k times the sum of G t over the thickness. Absent: 5/6 for one material, the [equilibrium of the layers](#a-sandwich-panel-its-shear-stiffness) for layers |
| `gauge_pressure` | both | Pa, uniform. Plates: on the top face, the load −p along z. Shells: on the side the facet normals point away from, the load −p n |
| `point_forces` | both | `[{"position": [x, y], "force": Fz}]` (plates, N along z) or `[{"position": [x, y, z], "force": [Fx, Fy, Fz]}]` (shells); each position must be a mesh vertex |
| `temperature_change`, `temperature_gradient` | both, layers only | K at the mid-surface and K/m through the thickness, uniform; every ply material must give `linear_expansion_coefficient` (0 for a ply that does not expand) |
| `supports` | plate, required | `{side: "clamped" \| "simply_supported" \| "simply_supported_soft"}` |
| `membrane_supports` | plate, layers only | `{side: "fixed" \| "normal" \| "tangential"}`: the in-plane displacement |
| `surface` | shell, required | `{"type": "plane"}`, `{"type": "cylinder", "radius": R}` or `{"type": "sphere", "radius": R}`; the last two take `"closed": true` (below) |
| `material_axis` | shell, layers only (required there) | `[x, y, z]`, global: projected on each facet it is the fibre angle zero |
| `traction` | shell | `[x, y, z]` Pa per unit mid-surface area, global (self-weight, snow) |
| `held` | shell, required | `{side: ["clamped"] or components}`, components of ux, uy, uz, rx, ry, rz (global axes), held at zero on every vertex and edge midpoint of the side; or an object with values, `{"ux": "0.1 mm", "ry": "0.5 deg"}`, which leaves the components it does not name free. **With values given, the run reports a rotation above 0.3 rad but not a deflection that is too large**: the theory is linear, so keep rotations below about 0.1 rad (6 deg) and deflections below about half the thickness |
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

The summary adds the engine function, the mesh counts, the strain energy, the largest displacement, for an isotropic section
`maximum_von_mises_stress` (on the two faces, at the centres of the triangles, so below the true peak at an edge: in `plate_mindlin_square` by 8 % on its 32 × 32 cells and 2 % on 128 × 128), the summed
reaction, `rounding_error_estimate` (what rounding still leaves in the deflection and rotation, as a part of them:
[plates](../galerkin/mindlin_plate.md#solving-and-rounding)) and, for a laminate, the plies and the laminate's A, B, D and A_s (`galerkin.laminated_plate.laminate_stiffness`).

## Is the mesh fine enough?

### Plates: estimated in every run

A plate's answer is too soft on a coarse mesh, and most of all on cells that are much longer than wide: a strip whose cells were
14 times as long as wide came out 41 % too flexible. `mechanics.plate2d` estimates that error from the solution, without solving again, and
warns `W-PLATE-MESH` when it is above 3 % of the deflection or the moments. The message says how far off which value is and gives a
`mesh.subdivision_count` that is enough; finding that count solves finer meshes, only when there is something to warn about.
Results do not change, `--strict` stops at the warning and `accept` lets it through.

- **What is estimated:** the element takes the shear strain from the rotation's edge averages and the deflection as linear on a
  triangle; what these two leave out, times the shear force and the load, is the error of the load's work. A further term is the layer
  along free edges of a thick plate that the mesh does not resolve. For the largest deflection the check adds how far its peak lies
  between the vertices, and for the moments what their values at the centroids lose.
- **What it stands for:** the largest deflection, and the bending moments over the whole plate (the root of the integral of their
  squares). It says nothing about the peak moment at a corner or under a point force, which grows with every finer mesh, or about large
  deflections.
- **How well it does:** on random plates that were not used to choose the rule, all 102 whose answer was more than 5 % off were warned about, and
  none of the 160 that were within 1 %. The largest error left without a warning was 3.4 %. The advised count gave values within 2 % and no
  further warning for all but one of 143 plates, whose deflection was 2.2 % off; in an earlier set one plate, its peak beside the thin layer of a
  free edge, was left 3.3 % off. A thicker plate with free edges deserves a second look with a finer mesh.
- **Registered criteria not met:** set before measuring: no miss above 5 %, at most 2 % false warnings, advised counts within 2 %. The first rule
  missed 1 of 66 plates with mixed supports, warned about 2 of 22 good ones and advised too little for 2 of 85. The rule was changed after seeing
  this, and once more after new plates (1 of 55 missed, 3 of 72 counts short); the numbers above are the last rule's on further new plates, where
  the advised count still fell short once. 29 plates whose reference had not settled were left out.
- **With temperatures:** the estimate is less sure, because the parts of the deflection from the load and from the temperature may cancel. Of 43 laminates with a
  temperature change or gradient that were more than 5 % off it missed 5 (by up to 13 %), it warned about 2 of 3 that were right within 1 %, and the advised
  count left 3 of 40 between 2.0 and 3.1 % off. The registered criteria were not met here. Solve such a plate again on twice the cells.
- **A shell on a plane has it too**, with its layers, its weight and forces across it, when it is bent more than pulled. Under a point force only the deflection
  is judged there. Of 40 random ones, half of them layered, all 14 that were more than 10 % off were told and neither
  of the 2 within 1 %; the advised count came within 1.6 %. One that was 7 % too stiff was told that it was too soft.
- **Not for curved shells.** Their error comes from the flat facets and from edge layers, which the estimate does not see: of 40 curved shells
  that were more than 5 % off it missed 27. For those there is the check below.

### Curved shells: solved again where the cells are long

On a coarse mesh of a thin curved shell the answer can be wrong by tens of per cent, or many times, and look smooth. The cells around the curve
decide it: flat facets are fine enough while a cell is not longer than about √(R h), R the radius and h the thickness (of layers, that of one material as easy to bend
beside its stretching). `mechanics.shell3d`, `mechanics.shell_modes3d` and `mechanics.shell_buckling3d` compare every curved shell's cells with that. Where they
are longer (twice as long along a cylinder's axis), the document is solved once more on a finer grid, of at most 12,000 triangles. `W-SHELL-MESH` is raised when the largest
displacement, a frequency or the lowest load factor differs by more than 5 %. The message says by how much and to which side, and a `mesh.subdivision_count` to use.
**A buckling load is usually too high on a coarse mesh, which is the unsafe side.**

- **Results do not change**; they are those of the document's own grid. `--strict` stops at the warning.
- **Time:** in the samples below the second solve added 2 s or less for half of the isotropic shells and 26 s at most, with three runs at a time. `"results": {"mesh_check": false}` leaves the second solve out; the log and the summary then say
  that the mesh was not checked. `true` on a static shell asks for the comparison in the next section instead, and only that one is made.
- **When the finer grid is too large to be solved,** the message comes from the length of the cells alone, from 1.5 √(R h) on, and says so.
- **How well it does:** on 210 random cylinders and spheres that were not used to choose the rule (static, frequencies and buckling, 60 of them of one to four
  plies), against four or eight times the cells: 93 of the 94 whose answer was more than 10 % off were told, always to the right side, and 1 of the 56 within 2.5 %.
- **Registered, not met:** all above 10 % told (the one missed was a frequency 10.4 % too low, whose cells were shorter than the limit); advised counts never more than 10 % off (68 of 74 were
  within 5 %, two were 11 and 14 % off); at most 5 s or six times the run added in 95 % of the documents (89 % of the isotropic ones, 72 % with layers). An earlier rule
  missed 1 of 61 and named the wrong side for 3; it was changed after seeing that, and the numbers above are from new documents.
- **What it does not see:** stresses (they settle later than the displacement, and never under a point force), a wrong finer grid that agrees with the
  first by chance, and shells below the limit.

### Pressure on a thick curved shell

`gauge_pressure` acts on the middle surface, by convention. The face it is really on is larger outside and smaller inside: 1 ± h/2R times on a cylinder, the square of that on a
sphere. Above h/R = 0.1 `W-SHELL-THICK` says so for static and buckling documents. A positive pressure is taken to be on the outer face, a negative one on the inner face.

- **Under inner pressure multiply the displacement by the named factor.** Beside other loads the message names it for the pressure instead.
- **Under outer pressure there is no factor.** The displacement is too small, by up to about 0.8 h/R, by how much depends on the shell: the ratio of the areas mends held cylinders, and makes
  a long tube (−6.5 to +12 % at h/R 0.4, by Lamé's solution) and a sphere (−16 to +21 %) worse.
- **A buckling load under outer pressure can be too high** by that ratio, which is the unsafe side.
- **Do not multiply the stresses.** Shell theory gives them too low in a thick shell, by up to about h/R on a cylinder and 1.4 h/R on a sphere, which is the unsafe side.
- Nothing is said of a pressure whose load is less than a tenth of the other loads.
- Above h/R = 0.4 the message says to solve a body, with `mechanics.elasticity3d` or `mechanics.buckling3d`.
- **How well it does:** on 40 random closed cylinders against 3D elasticity (h/R 0.05 to 0.6, not used to choose the rule) all 21 whose displacement was more than 10 % off were
  told. Up to h/R = 0.4 the displacement was up to 31 % too large under inner pressure, and within 9 % after the factor; under outer pressure up to 19 % too small. The stresses were up to 0.89 h/R too low.
- **Registered, not met:** within 10 % after the factor, which was then named for outer pressure too (one of those was 11 % off; that factor was taken out after an independent review); nobody told whose displacement and stress are both within 5 % (1 of 34 was).
- The sphere was compared with Lamé's solution only, and the buckling load's bound follows from the area; neither was measured in 3D.

### A temperature that buckles

A plate or shell whose sides cannot move in buckles when it is warmed enough, and the linear solve does not show it: a flat plate stays
flat. `W-THERMAL-BUCKLING` says so at `physics.<name>`, with the temperature at which it starts. A copper plate of 100 × 100 × 1 mm
held on all sides buckles at 19 K.

- The run takes the membrane force of its own solve and finds the first [buckling load](../galerkin/plate_shell_buckling.md) of the
  same stack on the same supports. Only the part of the temperature grows; a pressure, a force and given displacements stay as they are,
  and the message says so when they buckle it alone. A pressure keeps its direction.
- A factor between 0.8 and 1.4 is found again on twice the cells each way, and one below 1.4 on cells longer than an eighth of the
  shorter side, where a flat plate can come out at half its factor, on cells no longer than that. Above 40,000 triangles that is left
  out, and the message says so.
- On long cells a thin curved shell holds far too much: 24 times on 4 cells to a side of a 100 × 100 mm cylinder of 100 mm radius and
  0.03 mm thickness. Where cells are longer than 2.5 √(R h), the buckling is found on cells that are not; where that takes too many
  triangles, `W-CHECK-FAILED` says that it was not settled.
- To save that second mesh, cells r times 2.5 √(R h) long are trusted when they hold 1.4 r² times the loads: on 3 to 8 cells to a side
  they came out at 0.16 to 0.77 of r² times too high. On 2 cells to a side (r of 11 to 16) it was 1.3 to 1.4 times r², and 12 to 37
  times r² with only the curved sides held. So above r = 8 the shorter cells are always used, whatever the given ones say.
- Without `temperature_change` and `temperature_gradient` nothing is looked at. With them it takes one more factorization, and about ten
  where other loads act and it buckles.
- It is the buckling of a perfect flat or curved piece by linear theory. A stack that is not symmetric bends from the start.
  [`mechanics.shell_large_displacement3d`](shell_large_displacement3d.md) follows the plate or shell beyond it.

Judged on clamped plates and strips against 5.33 π² (t/b)² / (12 (1 + ν) α) and π²/3 (t/L)² / α (within 5 %) and on random laminates,
flat, cylindrical and spherical, some with a pressure or a gradient, against three times the cells each way
([`tests/simcase/test_thermal_buckling_shell.py`](../../../tests/simcase/test_thermal_buckling_shell.py)):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| TB1 random laminates | 187 | none that buckles below 0.9 of its temperature missed; none above 1.1 said to buckle | 0; 0 |
| TB2 cost | the same | 3 times the static solve | 1.5 times in the middle where nothing is said, **more than 3 times in 108, up to 78 times (1.6 s) near buckling, and 6.2 s at the most: registered, not met** |

**Cause of the TB2 miss:** near buckling, and where the cells are long, a second mesh of at least four times the cells is solved, and its factor is found as well.

### The stress under a point force

A force at a point has no largest stress: near it the moment grows without limit, and every halving of the cells adds 3 (1 + ν) ln 2 / (2π) × P/h² to the stress on the faces.
`W-POINT-STRESS` is raised by static plates and shells of one material when the largest von Mises stress is at a point force, or would be there after two halvings, and names that step. With layers
it is raised when the lowest reserve factor is there. A force **along** the surface is worse: the stress grows as 1/r, every halving of the cells about doubles it, and the message says that. The displacement is not affected. For a stress, spread the force over the area it really acts on, in a 3D document.

- **How well it does:** on 48 random plates and shells not used to choose the rule, all 40 whose largest stress still grew by more than 10 % from twice to four times the cells were told, and
  none of the 3 where it changed by less than 2.5 %.
- **Registered, not met:** the named step within 20 % of the measured one for 80 % of those told. It was 32 of 42: where another place has the largest stress at first, less is added. An
  earlier rule missed 7 of 45, whose largest stress was elsewhere on the first grid; it was changed after that. Of 40 new shells with a force along the surface the stress grew in 38, and all of them were told, and "about doubles" was right (1.6 to 2.2 times)
  for 28 of 35, just the 80 % registered (27 of 34 before an error in the cells' size was mended): a part of the force across the surface or a pressure beside it makes it less.

### The stress at a side or a corner

The largest von Mises stress, and with `failure` the lowest reserve factor, are read at the middle of the triangles, a third of a cell from a side. Beside a clamped side the bending moment is largest at the side
itself, so what is read is on the **unsafe** side: 25.1 MPa for 27.4 in `plate_mindlin_square`, a factor of 1.757 for 1.51 in `plate_laminate_reserve`. `W-EDGE-STRESS` says so and names the value at the side. The
reported values do not change, and nothing is solved again: three rows of cells are continued to the side. It is raised when the stress there is more than 6 % higher, or the reserve factor as much lower.

- **At a corner** the stress often has no limit, above all where a held side meets a free one. The message then says roughly what two halvings of the cells would give, or
  that it may be worse than the value at the end of the side. These numbers are rough: with layers 27 % were more than 10 % off on the
  unsafe side and 20 % on the safe one. Take no strength from such a corner.
- **How well it does**, on documents not used to choose the rule, against grids drawn close at the sides (value within a quarter of a cell of a corner left out): with layers, 376 of the 385 random plates and shells whose
  factor was more than 10 % too high were told; of one material, all 207 whose stress was as much too low. Away from the corners the named number was within 10 % in 88 % with layers and 94 % of
  one material. Where it was not, the truth was worse still in these documents; in an independent review it was worse in 4 of 12
  and better in the others.
- **Registered, not met:** every layered document more than 10 % off is told, and at most 5 % of those within 3 %. 9 of 385 were missed, by 11 to 106 %: 6 at corners whose growth does not show on the document's
  grid and 3 at sides, one of them of a cylinder panel with 8 cells across. 5 of 45 that were right were told, and 4 of 21 of one material.
- **Silent** where the reserve factor stays above 100, where the temperatures alone fail a ply, with fewer than three cells along a side, for layers without `failure`, within two cells of a point force, and when
  [`W-POINT-STRESS`](#the-stress-under-a-point-force) is raised. In a ply-discount study it speaks of the first ply only.

### A second grid: `results.mesh_check`

`"results": {"mesh_check": true}` solves the document a second time on another grid and reports how much the displacement
**changed**. It is off by default.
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
| `not_compared` | the solve on the second grid failed, for example for want of memory | the document keeps its result, and the same warning says why nothing was compared |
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
- Studio does not show the check yet and refuses a document that asks for it.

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
- A coarse grid on a thin curved shell can be wrong by tens of per cent. `W-SHELL-MESH` tells most of them, by a second solve
  ([how well](#curved-shells-solved-again-where-the-cells-are-long); [measured errors](../galerkin/shell.md#how-large-the-facet-error-can-be)). It does not judge stresses.
- By default a plate's grid has all its cell diagonals in one direction ([the plate's grid](#the-plates-grid)), so on a coarse mesh a mirrored load does not give exactly the
  mirrored result. The effect falls with refinement. It is largest in shear: the engine's shear
  [buckling loads](../galerkin/plate_shell_buckling.md#limits) of the two signs differ by 12 to 15 % at 16 × 16
  cells. A shell on a plane has alternating diagonals.
- The engines' own limits apply: flat facets need small facet angles in bending boundary layers, coarse meshes of
  very thin bending-dominated shells lock, and rounding grows like (span/thickness)²
  ([shells](../galerkin/shell.md#limits), [laminated plates](../galerkin/laminated_plate.md#limits)).
