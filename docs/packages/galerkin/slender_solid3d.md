# Slender and thin 3D solids: when tetrahedra are too few or too long

**English** | [한국어](../../locales/ko/pages/packages/galerkin/slender_solid3d.md)

[galerkin overview](overview.md)

A bar or a plate modelled as a 3D solid bends, and tetrahedra can be far too stiff for that without any sign in the
result. `slender_solids` says, from the mesh and the supports alone, which solids are at risk, and the structural solvers
warn with it.

```python
from galerkin.mesh3d import box_mesh
from galerkin.slender_solid3d import slender_solids

mesh = box_mesh(0.12, 0.018, 0.012, 24, 4, 3)
clamp = {(int(n), a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
for solid in slender_solids(mesh, prescribed_displacement=clamp):
    print("xyz"[solid.axis], solid.elements_across, "elements across; use at most", solid.advised_extent, "m")
```

These solvers call it themselves and issue one `LinearTetrahedraLockingWarning` (four-node tetrahedra) or
`CoarseThinPlateWarning` (ten-node) for the worst solid, at the line that called them: `solve_elasticity_3d`,
`solve_thermoelasticity_3d`, `solve_thermoelasticity_history_3d`, `solve_structural_modes_3d`, `solve_structural_harmonic_3d`,
`solve_structural_transient_3d`, `solve_random_vibration_3d` and `solve_response_spectrum_3d`; `ThermoelasticOperator3D`,
once when it is built; `solve_elasticity_adaptive_3d`, for its last mesh; and `solve_linear_buckling_3d`,
`solve_prestressed_modes_3d`, `solve_prestressed_harmonic_3d`, `solve_rotating_modes_3d`, `campbell_diagram_3d` and `critical_speeds_3d`, for the supports of the
vibration, not those of a separate prestress. `solve_connected_elasticity_3d` and `solve_connected_modes_3d` warn too and count
[what their connections hold](#solids-held-by-connections); when the shape shows nothing, `solve_connected_modes_3d` judges its modes
too (`LockingWarning`). On four-node tetrahedra
`solve_structural_modes_3d` and `solve_prestressed_modes_3d` judge their own result instead (`LockingWarning`). A warning changes no result. Silence a solve you have checked with
`warnings.filterwarnings("ignore", category=LinearTetrahedraLockingWarning)`; a caller that reports `slender_solids` itself wraps
its solves in `with slender_solids_reported():`. With a list, `with slender_solids_reported(found):` puts there the
`SlenderSolid3D` records that the solvers would have warned of: a solver knows what its links and springs hold.

Most 3D structure documents of simcase turn the same result into the warnings
[`W-P1-LOCKING` and `W-P2-THIN-PLATE`](../simcase/mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending).

On hexahedra bending needs few cells, but a stress averaged over a cell needs more: `cells_across(mesh, *, prescribed_displacement)`
takes a `HexMesh3D` and gives `(cells, axis, thickness, reach)` for the solid with the fewest cells across its thickness among
those that reach at least 2 thicknesses from their supports, or None. No solver calls it; simcase warns with it
([`W-CELL-MEAN-STRESS`](../simcase/mechanics_elasticity3d.md#hexahedra)).

## What is reported

`slender_solids(mesh, *, prescribed_displacement)` takes a `Mesh3D`, a `QuadraticMesh3D` or a `CurvedMesh3D` in metres and the supports as the
solvers take them, and returns a list of `SlenderSolid3D`, worst first. Along each of x, y and z, for each solid (tetrahedra
joined by shared nodes):

| Quantity | Meaning |
|---|---|
| `thickness` t | the solid's extent along `axis` |
| `reach` S | the largest distance, in the plane normal to `axis`, from a node to the nearest node whose displacement along `axis` is prescribed; 0 for a solid held over its base |
| `element_extent` l | half of the solid's volume is in tetrahedra of at least this size, a tetrahedron's size being its largest extent along x, y or z |
| `elements_across` | t / l |
| `plate_ratio` | l² / (t S) |
| `advised_extent` | an element size to ask a mesher for, at which the solid is not reported: t / 9, or √(t S) / 1.5 for ten-node tetrahedra. Elements come out up to 1.36 times the size asked for |

A solid is reported when S ≥ 2 t and

- **four-node tetrahedra:** fewer than 6 elements lie across the thickness. The error follows t / l and hardly the
  slenderness: [table](../simcase/mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending);
- **ten-node tetrahedra:** l² / (t S) exceeds 1, and the solid is at least 2 l wide in both other directions.

Ten-node plates one element thick, uniform load, deflection error against 27-node hexahedra. At one value of l² / (t S) it
is the same for S from 10 to 200 thicknesses:

| l² / (t S) | Simply supported | Clamped |
|---|---|---|
| 6.25 | −52 to −57 % | −66 to −73 % |
| 3.1 | −22 to −24 % | −32 to −37 % |
| 1.56 | −8 to −10 % | −13 to −18 % |
| 0.78 | −2 to −3 % | −4 to −6 % |
| 0.39 | −1 % | −2 to −4 % |

The thresholds were chosen from these tables. On plates not used for them (2:1, simply supported, Poisson ratio 0, S of 30 and
80 thicknesses, against Navier's series) a ratio of 2.5 gave −8 %, reported, and 0.5 gave −1 %, not reported.

## Solids held by connections

[Links, springs and bolts](structural_connections3d.md) can hold a solid that has no support of its own. The two solvers count as
supports, along each axis:

- supported nodes, and the faces of a link whose point is held along the axis;
- for a solid that none of these holds along the axis: the faces of a link with a spring to ground that acts along it;
- for a solid that has none of these either: the faces where a rigid link, a spring, a bond or a pretension section joins it to a
  solid that is held.

A link that only carries a load or a mass does not count, so a cantilever with a force on a link at its tip is read over its full
length. `slender_solids` called on its own sees only the `prescribed_displacement` it is given.

Each solid is read alone, then the solids that bonds and pretension sections join as one, then those that rigid
links over two solids join too, then those of every rigid link; the worst reading counts. A row of short blocks bends like a bar. The warning then says "the joined solids". Measured with a sideways force at the end, four-node against
ten-node tetrahedra, blocks of 1 × 1 × 1 (criteria registered first):

| Case | Error at 2 / 4 / 6 elements across | Reported |
|---|---|---|
| 3, 5 and 10 blocks joined by bonds, sections or rigid links | −46 to −49 % / −20 to −22 % / −11 to −12 % | yes / yes / no |
| Two blocks 8 apart on one rigid link | −49 % / −22 % / not run | yes / yes |
| Four legs of 5 bonded blocks under one rigid link, pushed sideways (added after the results) | −43 % / −19 % / not run | yes / yes |
| The same legs, blocks joined by rigid links instead (added after the results) | −43 % / −20 % / not run | yes / yes |
| Two blocks joined by a spring of 0.01, 1 and 100 times E × length | −1 %, −32 %, −43 % at 2 | no: **registered, not met** for the last two |
| A block and half a block, bonded | −39 % at 2 | no: **registered, not met**; shorter than 2 thicknesses |

A spring joins nothing here, because a soft one lets the solids move apart; behind a stiff one the row goes unseen. No case with an
error below 5 % was reported.

## How far each model goes

Error against beam and thin-plate theory, one element through the thickness, by length over thickness. The bar is clamped at
one end with 40 elements along it; the plate is simply supported, 8 × 8 elements on a quarter for the solids and 16 × 16 on the
whole plate for the shell. "Refused" means that the solver stopped with an error.

| Bar | 100 | 200 | 300 | 500 | 1000 |
|---|---|---|---|---|---|
| Deflection, four-node tetrahedra | **−91 %** | **−97 %** | **−98 %** | **−99 %** | **−100 %** |
| Deflection, ten-node tetrahedra | −0.55 % | −0.56 % | −0.56 % | −0.56 % | −0.57 % |
| First frequency, four-node tetrahedra | **+211 %** | **+458 %** | **+696 %** | **+1190 %** | **+2450 %** |
| First frequency, ten-node tetrahedra | +0.33 % | refused | refused | refused | refused |

| Plate | 100 | 200 | 300 | 500 | 1000 |
|---|---|---|---|---|---|
| Deflection, ten-node tetrahedra | −2.7 % | −7.6 % | **−14 %** | **−30 %** | **−60 %** |
| First frequency, ten-node tetrahedra | +1.5 % | +4.6 % | **+9.0 %** | refused | refused |
| Deflection, [shell](shell.md) | +0.57 % | +0.53 % | +0.53 % | +0.52 % | +0.52 % |
| First frequency, [shell](shell.md) | 0.00 % | +0.03 % | +0.04 % | +0.04 % | +0.04 % |

For a plate or a curved panel use the [shell](shell.md) or the [plate](mindlin_plate.md); for bars, a
[frame](frame3d.md). For a solid that must stay 3D, use ten-node tetrahedra (`QuadraticMesh3D`) or
[hexahedra](hexahedra.md).

## What it misses

- **No warning does not mean accurate.** The rule is about the bending of slender and thin solids only.
- One size stands for the whole solid. It goes by volume, so refining the elements at the support alone does not hide a coarse
  rest: a 10 × 1 × 1 cantilever with 6 elements across, 16 along the first tenth and 9 along the others deflects 39 % too
  little and is reported.
  What one size cannot see, measured by an independent review on slender solids (deflection against ten-node tetrahedra):

  | Mesh | Reported | Error |
  |---|---|---|
  | Coarse at the support only | no | −51 % |
  | A fine lump at the end of a coarse bar | no | −49 % |
  | A thin tongue on a thick solid | no | −43 % |
  | A coarse lump at the end of a fine bar | yes | −6 % |
- **The load is not looked at.** A bar in pure tension or compression is reported although it is solved well.
- A wide cantilever on ten-node tetrahedra bends one way only and is reported too: at 8 elements along it, l² / (t S) of 3.1
  went with an error of −4 %.
- Only the outer box of each solid is read. A thin part of a thick solid, a tube, a shell, an L-shape and a solid that is thin
  along another direction than x, y or z are not reported.
- A solid shorter than 2 thicknesses is not reported, although a coarse mesh of it is inaccurate too: a cube pushed
  sideways deflects 33 % too little on 2 four-node elements.
- Bonded interfaces that join solids of separate nodes are not seen by `slender_solids` and the solvers without connections: each
  side is read alone, with its own supports. The two solvers with connections do see bonds, sections and rigid links.
- Solids joined by springs are never read as one, however stiff the spring.
