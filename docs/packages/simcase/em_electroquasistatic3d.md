# 3D electroquasistatics documents (`em.transient_electroquasistatic3d`, `em.electroquasistatic3d`)

[한국어](../../locales/ko/pages/packages/simcase/em_electroquasistatic3d.md)

Conduction and polarization together on a `3d` component. The physics entry, materials, warnings and results are those of the
[2D documents](em_electroquasistatic2d.md); the mesh and the conductors are those of
[`em.electrostatics3d`](em_electrostatics3d.md). This page gives what differs. The solve is galerkin's
[3D electroquasistatics](../galerkin/electroquasistatic.md) on linear (P1) tetrahedra. **There is no magnetic induction**: no
skin effect, no inductance, no wave propagation. Breakdown and discharges are not in the model either.

```json
{
  "openphysics": "0.3",
  "name": "Conductance and capacitance of two electrodes between grounded plates (3D)",
  "geometry": {"version": 1, "components": {"cell": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -6, "xmax": 6, "ymin": -3, "ymax": 3, "zmin": -4, "zmax": 4},
    "background": {"material": "liquid"},
    "features": [
      {"name": "west_electrode", "type": "sphere", "cx": -3, "cy": 0, "cz": 0, "r": 2, "material": null},
      {"name": "east_electrode", "type": "sphere", "cx": 3, "cy": 0, "cz": 0, "r": 2, "material": null}]}}},
  "materials": {"liquid": {"relative_permittivity": 80, "electrical_conductivity": "0.01 S/m"}},
  "physics": {"field": {
    "type": "em.electroquasistatic3d",
    "frequency": {"unit": "Hz", "values": [1000, 1000000]},
    "prescribed_electric_potential": {"west_electrode": "1 V", "east_electrode": "-1 V", "z0": "0 V", "z1": "0 V"},
    "admittance_matrix": {"ground": ["z0", "z1"]}}},
  "mesh": {"element_size": "0.33 mm"},
  "study": {"type": "single"}
}
```

This is `examples/simcase/em_electrode_pair3d.json`. It has 16,373 nodes and takes about 20 s. Against 0.27 mm elements (27,968 nodes) the
conductance of one electrode is 0.2 % high and that between the two 0.3 %; with 0.55 mm elements they are 0.8 and 1.6 % high, and
`W-FIELD-RESOLUTION` is given. `examples/simcase/em_charging_layered_plate3d.json` is the two-layer
relaxation of the 2D example as a plate.

## What differs from 2D

- **Geometry and mesh**: as in [`em.electrostatics3d`](em_electrostatics3d.md): a lone slab `layers` feature by extrusion,
  other shapes by meshloom. `mesh.element_size` is required.
- **Conductors**: a name selects exterior faces: a domain side, a tag, or a void feature, whose wall is the electrode. A
  zero-thickness sheet inside the body is not taken.
- **Totals**: every charge, current, power, energy and admittance is a total (C, A, W, J, S), without `_per_depth`.
- **Arrays**: `tetrahedra` and `tetrahedron_regions` instead of the triangles, and three field components.
- **`W-POTENTIAL-JUMP`** needs a common edge: two conductors that touch at a corner point alone have a finite charge.
- **`W-QUASISTATIC`** has no exact field to use: each body of joined conducting regions counts ωμ0|σ − iωε|D²/3 of its share
  of the terminals' power, D the longest side of its bounding box across the current. That is right for a layer between
  electrodes fed at one end and too large for a loop, so the message says «up to».
- **`W-FIELD-RESOLUTION`**: on concentric spheres the estimate was 0.5 to 2.3 times the error where that was over 0.8 %. On 11
  coarse documents with one or two spheres in a box it was 1.2 to 4.2 times the error for electrodes, and for lossy bodies down to
  0.3 times: that flat faces take a part of a curved body's volume away is not in it. In a review's 40 documents it was sometimes far too large:
  54 % where the error was 0.8 %, 40 % where it was 2.4 %. It took 1.1 times as long as the solve
  itself at 41,000 nodes.
- **`W-CONTACT-WITHOUT-AREA`**: a contact [along an edge](contact_without_area_currents.md) counts as well as one at a point.
- **Region names**: on the extrusion route a region has its material's name.

## Size

At most **75,000 nodes**, checked on the mesh before the solve (`E-MESH-COUNT`), 20,001 instants, and 2 GiB of result arrays.
A two-layer plate of 73,955 nodes took 38 s and 1.3 GiB for 5 equal steps, and 28 s and 2.0 GiB for one frequency (one thread
of a 4-core Linux machine, one run each). Each new step length and each frequency is factorized anew.

## Validation (2026-12-24)

Registered with the 2D checks before the implementation; `tests/simcase/test_em_electroquasistatic3d.py`.

| Check | Bound | Result |
|---|---|---|
| K1: arrays of three documents of each type against a direct galerkin call | same SHA-256 | same |
| K2: relaxation of two layers, τ/80 steps to 5τ: interface potential; interface charge; delivered charge | 1e-5 | 1.4e-6; 2.3e-6; 1.1e-6 |
| K2: the same from 1e-13 s to 1e4 s, 20 points a decade: interface potential | 5e-4 | 1.5e-4 |
| K3: capacitive divider at index 0; resistive one after 60 τ, of 10 V | 1e-12; 1e-10 | 2.7e-16; 3.6e-16 |
| K4: impedance, parallel R and C and tan δ of three lossy capacitors at 1e-3, 50 and 1e6 Hz | 1e-12 | met |
| K7: floating copper: one potential from the first step on; net charge; sum of the terminals' charges | 1e-12 | met |
| K8: without conductivity, against `em.electrostatics3d`: charge and capacitance matrix | 1e-12 | met |
| K9: one shape in nm, um, mm and m | 1e-9 | met |

- K7, one potential at index 0: 0.70 V apart at 1.5 V between the electrodes against the bound 1e-12: **registered, not met**.
  As in 2D, no conduction has happened yet at index 0. The test checks from the first step on (post hoc).

These checks have flat layers, which linear elements hold exactly. The mesh error on curved bodies is galerkin's
([spheres under refinement](../galerkin/electroquasistatic.md#spheres-under-refinement-c4a)); refine and compare. Phases
against a run in time were compared in 2D alone.
