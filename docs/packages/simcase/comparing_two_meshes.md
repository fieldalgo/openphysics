# Comparing two meshes

**English** | [한국어](../../locales/ko/pages/packages/simcase/comparing_two_meshes.md)

Solving a document on two meshes shows how much a result still moves. It says something only about the number you look at, and
**some numbers cannot move: the data you gave fix them.** The reaction to a given load is right on any mesh, while the displacement
beside it can be 20 % off.

## Which number to compare

Measured on the shipped examples, each on its mesh and on one with cells about 1.4 times as large:

| Given | Does not move | Compare instead | Example: what moved |
|---|---|---|---|
| loads on a held body | the sum of the reactions | the largest displacement, the strain energy; a stress away from corners | `shell_cross_ply_panel`: displacement 3.8 %; on half its cells 20 % |
| a heat source | the heat leaving, the heat from solid to fluid | the largest temperature | `thermal_regions`: 0.14 % |
| an inflow velocity | the flow rate at every opening | the pressure drop, the wall shear stress | `flow_channel_post`: shear stress 18 % |
| a current | the current of the port | the inductance, the resistance, the largest flux density | `em_magnetostatics_busbar_pair`: 2.9 % |
| temperatures on the boundary | the largest and smallest temperature | the heat through a boundary, the melted amount | `phase_change_neumann_strip`: latent heat 0.29 % |

Compare the number you need. If it is on the left, compare one from the third column as well.

## What a check says

`simcase._two_meshes.compare_meshes` gives the verdict for checks that solve a document twice. A relative change below 1e-9 is **not
judged**: "either the given data fix it, or these cells hold this solution exactly". The second happens too: a uniform stress or a
linear temperature (`elastic_plate`, `layered_wall`) is the same on every mesh, and right. The check cannot tell the two apart, so it
never calls such a number resolved. Among the others the one that changes most decides.

## What it does not catch

- **A number that is nearly fixed.** In a stepped bar pulled by a given force, the section force changes by 6e-7 between two meshes while the
  largest stress rises by 20 %. That is above 1e-9 and passes as resolved. Only a second, free number shows it.
- **Two meshes that agree and are both wrong.** With surface cells much higher than the skin depth, the loss of a conductor is first too large and
  then too small, so two meshes can give the same wrong value.
- **A stress at a sharp corner** has no limit to converge to: it grows on every finer mesh.
- Errors that no mesh removes: the model, the boundary conditions, the material data.

Tests: `tests/simcase/test_two_meshes.py`.
