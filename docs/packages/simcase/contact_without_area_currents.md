# Contacts without an area in other currents

**English** | [한국어](../../locales/ko/pages/packages/simcase/contact_without_area_currents.md)

[simcase overview](overview.md)

Two conductors that meet along an edge or at a point only have no area for a current to pass, and what the elements let through there depends on the
mesh. The documents below then warn with `W-CONTACT-WITHOUT-AREA`, by [the judgement of the conduction documents](electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point),
with the same factor of 20 and the same 1 %. The answers are what they were. Let the two overlap or share a side or a face, or leave a gap between them. `accept` in the entry acknowledges the warning.
A conductor that touches a terminal along an edge or at a point only is told in the same way.

## What is looked at

| Type | What the current is, and what a cell conducts |
|---|---|
| `em.electroquasistatic2d`, `em.electroquasistatic3d` | the phasor of conduction and displacement at each frequency; the modulus of σ − iωε. A dielectric 20 times as strong as what lies around it counts as a conductor |
| `em.transient_electroquasistatic2d`, `em.transient_electroquasistatic3d` | conduction and displacement over a step; σ + ε/step. At the first instant the charge, and ε. The instants looked at are the numbers 0, 1, 2, 4, 8, … and the last; one that moves less than 1 % of the charge of the largest of them is left out. Beside them, for each electrode, the step in which it moves its largest charge |
| `flow.mhd_duct2d`, `thermal.mhd_duct2d` | the current in the section, u × B included; it can go round without an electrode. Nothing is asked at a thin wall, which carries current along itself |
| `flow.mhd2d` | the current between electrodes of a given potential, [by another rule](#currents-that-pass-through-sides-only) |
| `electrochemistry.secondary2d`, `electrochemistry.tertiary2d` | the current of the electrolyte, the diffusion of its ions included, and apart from it that of the solid of the porous electrodes; in a transient run at the steps 1, 2, 4, 8, … and the last, and where a terminal moves its largest charge |

## How far the mesh moves the answer

How much a checkerboard (squares of 1 mm between two electrodes) changes with the mesh: the current on the two finest meshes, as
a difference of the finest. The sizes are 0.5, 0.25, 0.125 and 0.0625 mm for one frequency in 2D and about the axis, and 0.5, 0.25 and 0.125 mm
for the others:

| Case | Ratio 20 | Ratio 100 | Ratio 1000 to 1e6 |
|---|---|---|---|
| one frequency, 2D: conductors, or dielectrics | 6.2 % | 14 % | 17 % |
| one frequency, 2D: a conductor in a dielectric, 90° apart | 13 % | 17 % | 17 % |
| one frequency, about an axis | 5.7 to 12 % | 13 to 16 % | 16 % |
| one frequency, 3D, along an edge | 7.7 to 14 % | 14 to 17 % | 16 to 17 % |
| one frequency, 3D, at a point | 7.5 to 11 % | 32 to 50 % | 64 to 72 % |
| in time, 2D; 3D (charge at the last instant) | – | 8.7 to 10 %; 12 to 14 % | 10 to 12 %; 14 to 16 % |
| `flow.mhd_duct2d`, 0 and 0.5 T | – | 7.3 to 9.2 % | 9.6 to 13 % |
| `electrochemistry.secondary2d` | – | 9.9 to 10 % | 12 % (15 % beside voids) |
| `electrochemistry.tertiary2d` | – | 12 % | 6.6 to 14 % |
| solid of two porous electrodes, 18 pairs of conductivities and reactions | 0.3 to 30 % in all | | |
| `flow.mhd2d`, two liquids | – | 7.4 to 7.5 % | 10 % |

The difference between two meshes hides most of the error: in 2D the exact current is known, √(κ₁κ₂) times the depth, and at 0.0625 mm the one of
the run was 9.5 % too high at a ratio of 20, 66 % at 100 and about 140 times as large at 1e6.

## Currents that pass through sides only

The currents of `flow.mhd2d` pass through the sides of triangles, so nothing goes over a point and the answer is off the other way: at 0.125 mm it
gave 1.83 A where 3.0 A is exact at a ratio of 100, and 2.1e-4 A where 0.03 A is at 1e6. Where two liquids meet at a point among others that
conduct more than 5 times less, the run solves the potential once more with linear elements at the same velocity. Their current is too large, and on a checkerboard the exact
one lies about 0.3 of the way from the run's to it. The run warns where that estimate is more than 6 % from the current of an electrode, and names both currents.
The answer is not changed.

The factor, the 0.3 and the 6 % were chosen on 56 random lattices of 2 × 2 to 3 × 3 rectangles. Judged on 63 others, against a mesh many times finer: 33 currents
were more than 10 % off and all were told; 25 were within 2 % and none was told; 5 lay between. An earlier set of documents without electrodes was told falsely; they are not asked since.

## Limits

- **`flow.mhd2d` is not asked** without an electrode of given potential (in a uniform field no current then flows in the plane), nor beside a thin wall that conducts.
- **Through times not every step is looked at.** A current that goes over a contact only in other steps than those above, and is not the
  largest of an electrode, goes unsaid.
- **Two porous electrodes at one potential** that meet at a point can be told on a coarse mesh though nothing goes over: what leaves their cells
  there by the reaction counts as gone over. With two elements along a square the share was 1.4 to 1.5 %, with four 0.3 %.
- **`W-FIELD-RESOLUTION`** often comes beside it in an electroquasistatic document and advises smaller elements. At such a contact they do not
  help: change the drawing first.
- **The `admittance_matrix`** is not judged column by column: only the current of the written potentials is.
- In 2D an electroquasistatic or duct body that touches itself at a point beside voids is refused, not told.

## Validation

Registered before the sample was drawn: random lattices of 2 × 2 to 3 × 3 rectangles between two electrodes, in every one of these types.
What goes over each corner was counted from the potentials by a script of its own. 155 documents were solved, and after
`thermal.mhd_duct2d` was added 7 of that type (post hoc). The review then found a miss: an electrode that is on only between the instants looked
at, beside a circuit that is always on. The step of each electrode's largest charge is looked at since (post hoc); the histories were judged again, with 27 more in which the electrode
is on for a part of the time, and none was missed or told falsely.

| Gate | Limit | Measured | |
|---|---|---|---|
| Answers with and without the check, 14 examples and 10 random documents of each type | equal in every byte | equal, 114 solved and 25 refused alike | met |
| More than 1 % goes over and nothing is said | 0 | 0 of 101 | met |
| Nothing touches without an area and it is said | 0 | 0 of 61 | met |
| Time of the check as a share of the solve, the median of the sample | 5 % | 5.9 %, and 5.1 % after repeated work was taken out (post hoc; the same words in every document) | **registered, not met** |
| Time of the new default tests | 10 s | 4 s | met |

### Time in seconds

The time was missed because the lattices are small, most of them of 190 to 1,250 elements, where the check takes 0.2 to 11 ms. In larger documents with such a contact it took
(one thread, one run each):

| Document | Solve | Check | Share |
|---|---|---|---|
| one frequency pair, 2D, 19,507 and 86,594 triangles | 0.85 s, 4.46 s | 0.016 s, 0.074 s | 1.9 %, 1.7 % |
| in time, 2D, 18,804 triangles at 300 instants; 53,891 at 200 | 4.1 s, 8.7 s | 0.067 s, 0.14 s | 1.6 %, 1.6 % |
| one frequency pair, 3D, 51,378 and 131,287 tetrahedra | 3.5 s, 12.0 s | 0.21 s, 0.60 s | 5.8 %, 5.0 % |
| `electrochemistry.secondary2d`, 15,759 and 61,436 triangles | 0.12 s, 0.53 s | 0.011 s, 0.042 s | 8.7 %, 8.0 % |
