# What a warning means and when to accept it

**English** | [한국어](../locales/ko/pages/guide/warnings.md)

[Documentation home](../README.md)

A warning means that the run finished and that something in it is probably wrong by more than you would expect. The number is still returned.
This page groups the warnings you will meet most: what each one means, how far off the answer can be, what to change, and when it is fine to
accept it. The [list of all codes](../packages/simcase/document_format.md#cross-checks-and-the-extent-line) has the exact rules.

## First steps

1. **Read the message.** It names the place in the document, and most messages give the element size, the cell count or the time step to use next.
2. **Change that one thing and run again.** Compare the number you need, not the picture.
3. **Accept only what you have checked.** Write the reason, with the number you found:

```json
"physics": {"plate": {"type": "mechanics.plate2d", "accept": {"W-PLATE-MESH": "16 x 16 cells give 3.5 % too much, enough for a first look"}}}
```

`accept` stands in the physics entry; for `W-CURVED-VOLUME` it stands on the geometry component. It changes no result. It only lets
`simcase run --strict` finish with exit code 0 and keeps your reason in the result.

The numbers below come from shipped examples in `examples/simcase/`, changed as described and compared with the finest run named. They show the
size of the error to expect, not a limit: your model can be better or worse.

## The mesh is too coarse for a structure

| Warning | What it means | Change |
|---|---|---|
| `W-P1-LOCKING` | Linear triangles or tetrahedra are too stiff in bending, or in a nearly incompressible material. Deflections are too **small** | At least 8 cells through a wall that bends; in 3D `"element_order": 2` where the type takes it |
| `W-PLATE-MESH` | The cells of a plate are too large or too long. Deflections are mostly too **large** | The `mesh.subdivision_count` in the message |
| `W-MESH-CHANGE` | You asked for `results.mesh_check`, and another mesh gives another answer | The mesh in the message, then check again |
| `W-CRACK-GRID` | Too few cells in the crack or ahead of it. The stress intensity factors are off, and J about twice as much | The cell count in the message; 8 or more cells in the crack and ahead of it |

| Example and change | Mesh | Answer | The warning said |
|---|---|---|---|
| `elastic_plate.json`, left side clamped, pulled across at the right: largest displacement, against 320 x 64 cells | 10 x 2 | −46 % | `W-P1-LOCKING`, 46 % |
| | 20 x 4 (as shipped) | −18 % | `W-P1-LOCKING`, 18 % |
| | 40 x 8 | −5 % | nothing |
| `plate_mindlin_square.json`: largest deflection, against 64 x 64 | 4 x 4 | +36 % | `W-PLATE-MESH`, 15 % |
| | 8 x 8 | +12 % | `W-PLATE-MESH`, 11 % |
| | 16 x 16 | +3.5 % | `W-PLATE-MESH`, 4.4 % |
| | 32 x 32 (as shipped) | +0.7 % | nothing |
| `shell_cross_ply_panel.json` with `mesh_check`: largest displacement, against 64 x 64 | 8 x 8 | +111 % | `W-MESH-CHANGE` |
| | 16 x 16 (as shipped) | +12 % | `W-MESH-CHANGE` |
| `elastic_plate.json`, 100 x 100 mm with a 25 mm `edge_crack`, pulled at the top: K_I, against 128 x 128 | 8 x 8 | −11 % | `W-CRACK-GRID`, 15 % |
| | 16 x 16 | −5.8 % | `W-CRACK-GRID`, 8.3 % |
| | 32 x 32 | −2.6 % | nothing |

The percentage in a message is an estimate. On a very coarse mesh it can be too low, as for the plate of 4 x 4 cells: follow the advised mesh,
do not correct the answer by the percentage.

**Accept** when a finer run has shown that your number is close enough, or when you do not use the number: a locked part that only passes on heat, or a
shape for a drawing. **Do not accept** when the deflection, a frequency, a buckling load or a stress goes into a decision. The curved shell in the table was not
checked at all until `mesh_check` was asked for; `mechanics.shell3d` says so in its log.

## The shape is not the shape you drew

`W-CURVED-VOLUME`: a cylinder or a sphere is made of flat faces, so it has less volume in the mesh than drawn. Mass, heat and charge are short by the
same share; the bending stiffness of a bar and the flow through a pipe by about twice that.

| `explicit_taylor_bar.json`, radius 3.2 mm | Volume | The warning said |
|---|---|---|
| `element_size` 3.2 mm (as shipped, 8 sides) | −7.5 % | bending stiffness −15 %, mass −7.5 % |
| 2.5 mm and 1.6 mm (16 sides) | −1.9 % | bending stiffness −3.8 %, mass −1.9 % |

**Change** the `element_size` of that feature to the one in the message; the rest of the mesh can stay. **Accept** when the share does not matter for your number,
such as the temperature far from a small round part, or for a quick example, as the shipped one does.

## Two parts touch

A contact needs enough elements inside the small patch where the parts touch, not in the whole part.

| Warning | What it means | Change |
|---|---|---|
| `W-CONTACT-COARSE` | Fewer than about 3 elements from the middle of the patch to its edge: the force can be 5 to 40 % off, and with one or two nodes in contact several times | Smaller elements at both surfaces near the contact (`mesh.controls`) |
| `W-CONTACT-PRESSURE` | Enough for the force, not for the largest pressure, which can be up to 70 % too high | 6 elements from the middle to the edge, or do not quote the pressure |
| `W-CONTACT-LARGE-SLIDING` | The parts slide farther than an element, but the contact stays where it was paired at the start | `"sliding": "large"` |

| Example and change | | Answer |
|---|---|---|
| `contact_cylinder_on_block.json`: force, against 0.08 mm | `element_size` 1 mm, `W-CONTACT-COARSE` | +8.4 % |
| | 0.5 mm, `W-CONTACT-COARSE` | +2.0 % |
| | 0.25 mm, `W-CONTACT-PRESSURE` | +0.6 % |
| `contact_sphere_on_block.json`: largest pressure, against Hertz's 14.0 MPa for a deep block | 1 mm, `W-CONTACT-COARSE` | 46.9 MPa |
| | 0.5 mm (as shipped), `W-CONTACT-COARSE` | 27.4 MPa |
| | 0.33 mm, `W-CONTACT-PRESSURE` | 24.9 MPa |
| `sliding_cylinder_on_block.json`, slid by 2 mm | `"sliding": "small"`, `W-CONTACT-LARGE-SLIDING` | the contact stays at −0.05 mm |
| | `"large"` (as shipped) | it moves to 1.95 mm |

The last case is why a warning should be read even when the numbers look right: the largest pressures of the two runs differ by 0.2 %, and one contact is 2 mm
away from where it should be.

**Accept** `W-CONTACT-PRESSURE` when you use only the force or the approach, and `W-CONTACT-COARSE` when a second mesh gave the same force. **Do not accept**
`W-CONTACT-LARGE-SLIDING` when friction, wear or the place of the contact matters. The other `W-CONTACT-*` codes mostly say that the contact did not form or that
bodies passed through each other (`W-CONTACT-MISSED`, `W-CONTACT-NO-PAIRED`, `W-CONTACT-OUTSIDE-FACE`): correct the model, never accept those.

## The time steps are too long

`W-TIME-STEP`: the temperature between two stored times changes more than the step can follow. The error is largest just after a sudden change
and fades later.

| `transient_thermal_boundary.json`: a slab at 400 K cooled by air at 300 K for 80 s, against 1024 steps | Largest error at any stored time | At the end | The warning said |
|---|---|---|---|
| 1 step of 80 s | 2.8 K | 2.8 K | 7.5 K |
| 2 steps of 40 s | 2.4 K | 1.3 K | 10.8 K |
| 4 steps of 20 s | 2.0 K | 0.6 K | 3.6 K |
| 8 steps of 10 s | 1.5 K | 0.3 K | 2.7 K |
| 16 steps of 5 s (as shipped) | 1.1 K | 0.1 K | nothing |

**Change** `study.time`: short steps after each switch, longer ones later. The message gives a step. **Accept** when you need only the state at the end and half the
step gives the same one.

## The current runs in a thin skin

`W-SKIN-DEPTH`: at this frequency the current flows in a layer thinner than the elements. The loss, the heating and the resistance are off.

| `eddy_current_coaxial_line.json`: resistance of the rod, against 0.08 mm | Answer | The warning said |
|---|---|---|
| rod `element_size` 0.5 mm | +10 % | 6 % or more |
| 0.25 mm (as shipped) | +1.4 % | nothing |
| 0.12 mm | +0.3 % | nothing |

**Change** the `element_size` of the conductor, not of the air around it. **Accept** when you use only the inductance: with 0.5 mm it is 1.8 % off where the
resistance is 10 % off.

## Warnings you should not accept

These say that the answer is not one of your model: `W-FORCE-BALANCE`, `W-ENERGY-BALANCE`, `W-PIECE-DROPPED` for a part you need, `W-CONTACT-MISSED` and
`W-PEAK-UNBOUNDED` for the largest stress. Of `W-PEAK-UNBOUNDED` you can use the rest of the result, but no finer mesh will give you that largest value.

No warning is not a proof. Each check looks for one kind of error. For a number that matters, [run a second mesh](../validation/convergence.md).
