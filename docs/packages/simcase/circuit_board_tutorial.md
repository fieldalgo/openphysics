# How hot do the parts on a circuit board get?

**English** | [한국어](../../locales/ko/pages/packages/simcase/circuit_board_tutorial.md)

[Documentation home](../../README.md) · [Getting started](../../getting-started/index.md)

An 80 × 60 × 1.6 mm board with one full copper plane carries a processor of 2 W (15 × 15 mm) and a regulator of 1 W (6 × 6 mm)
in still air at 25 °C. This needs only the installed packages, not the 3D mesher `meshloom`.

```sh
python -m simcase example circuit_board_cooling -o board.json
python -m simcase run board.json
```

After about 2 seconds the report says:

```text
highest temperature by region: regulator 356.314 K (83.16 degC), copper_plane 356.251 K (83.1 degC), pcb 356.251 K (83.1 degC), processor 345.661 K (72.51 degC)
```

**Check it by hand.** All 3 W leave through the surface: 3 W / (10 W/(m² K) × 0.00968 m²) = 31 K, so the board is at 56 °C on average. The parts must be hotter than that and the far corners cooler.

## Put your own board in

- **Shape.** Each part is a `box` with its corners in millimetres. Make `domain` as large as the board and its tallest part: it cuts what reaches outside. The boxes must touch: a part starts at the height where the board ends, 1.635 mm here. A part that starts lower takes the place of the copper there and gets hotter.
- **Power.** `heat_source_density` is the power over the volume of the part: 2 W / (15 × 15 × 1 mm³) = 8.889e6 W/m³. Work it out again when a part changes its size. The run prints the watts: `heat made in the body: processor 2 W, regulator 1 W; together 3 W`.
- **Air.** `z0` is the underside, `z1` the top of the tallest parts and `void` the rest of the board's top and the sides of the parts. If two parts differ in height, the top of the lower one is in `void`. The four edges of the board are `x0`, `x1`, `y0` and `y1`; the example leaves them insulated. With air on them too the regulator is at 81.4 °C.
- **Copper.** Do not leave it out. The same board with no copper at all comes out at about 300 °C, because plain FR-4 (0.3 W/(m K)) does not spread the heat. For a plane with gaps, scale the conductivity by the share that is covered.
- **Element size.** 8, 4, 3 and 2 mm give 83.0, 83.2, 83.2 and 83.3 °C. Finer is not needed, and with a layer as thin as this copper the run is refused below about 2 mm: the stress that follows no longer solves.

`heat_transfer_coefficient` is the number that decides most, and the one you have to choose:

| Air around the board | Take about |
|---|---:|
| still air, with the heat radiated by a matt surface | 10 W/(m² K) |
| still air, bright metal or a tight case | 5 W/(m² K) |
| a fan, 2 m/s along an 80 mm board | 20 W/(m² K), or 25 with radiation |

They are rough: run the document with a lower and a higher value and look at both answers. The value for the fan is the formula for laminar flow along a plate, Nu = 0.664 Re^0.5 Pr^0.33.

## Why the document says `thermoelastic`

`thermal.steady3d` solves only the heat, but it meshes a body of boxes with `meshloom`. `mechanics.thermoelastic3d` first solves the same steady heat, and it can do so on a grid of hexahedra that needs no mesher. The stiffness and the expansion of the materials,
`stress_free_temperature` and `supports` are for the stress that follows. **The temperatures do not depend on them.** The stress of the example
is not that of a real board: it lies on a table that never lets go, and solder joints are not in it.

Studio does not run this document yet and says so: run it with `simcase run`.

[`thermal.steady3d`](thermal_steady3d.md) refuses this board with `meshloom` too: tetrahedra would have to be as small as the 0.035 mm of copper, about 50 million of them. In Python,
[`meshine.extrude`](../meshine/overview.md) and `galerkin.thermal3d.solve_steady_heat_3d` give 83.0 °C for this board.
