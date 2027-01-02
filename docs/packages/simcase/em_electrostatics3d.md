# 3D electrostatics documents (`em.electrostatics3d`)

[한국어](../../locales/ko/pages/packages/simcase/em_electrostatics3d.md)

`em.electrostatics3d` solves the electrostatic potential of conductors held at fixed potentials in
linear dielectrics on one version 1 `3d` component, and optionally their Maxwell capacitance
matrix. The solve is galerkin's [`solve_electrostatics_3d` and `capacitance_matrix_3d`](../galerkin/electrostatics_3d.md)
on linear (P1) tetrahedra: `−div(ε0 εr grad V) = 0`, with no free charge. Charges are in C, the
stored energy in J and the matrix in F.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

```json
{
  "openphysics": "0.3",
  "name": "Spherical capacitor",
  "geometry": {"version": 1, "components": {"capacitor": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -15, "xmax": 15, "ymin": -15, "ymax": 15, "zmin": -15, "zmax": 15},
    "background": {"material": null},
    "features": [
      {"name": "shell", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 10, "material": "ptfe"},
      {"name": "core", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 5, "material": null}]}}},
  "materials": {"ptfe": {"relative_permittivity": 2.1}},
  "physics": {"field": {
    "type": "em.electrostatics3d",
    "prescribed_electric_potential": {"core": "1 V", "shell": "0 V"},
    "capacitance_matrix": {"ground": ["shell"]}}},
  "mesh": {"element_size": "1 mm"}
}
```

This is `examples/simcase/em_electrostatics3d_spherical_capacitor.json`: a PTFE shell between a
void sphere of radius 5 mm (the inner conductor, its wall named by the feature id `core`) and the
outer sphere surface (`shell`). `examples/simcase/em_electrostatics3d_layered_plate.json` is a
10 mm × 10 mm plate capacitor with two dielectric layers on the `meshine.extrude` route.

## Input

- **Geometry**: one version 1 `3d` component, meshed on the routes of
  [`thermal.steady3d`](thermal_steady3d.md): a lone slab `layers` feature on `meshine.extrude` (tags `z0`,
  `z1`, `left`, `right`, `bottom`, `top`), every other component on meshloom (boxes, prisms,
  cylinders and spheres; experimental). A void feature (`material: null`) is a hole; its wall is a
  solid conductor when its feature id is named. `mesh.element_size` is required.
- **Materials**: local records or `"physmat:vacuum"`. `relative_permittivity`, one real number > 0 per
  material; default 1 (vacuum). A complex permittivity or a tensor is refused: this is a static,
  lossless, isotropic solve.
- **`prescribed_electric_potential`** (at least one name): `{boundary: volts}`. Each name is one
  conductor: the nodes of the exterior faces it selects (a domain side or tag, a feature id or a part
  name on the meshloom routes). The summary gives the charge on each.
- Every exterior face no name holds is **insulated** (zero normal electric flux density D); each mesh
  tag with such faces is reported as `I-DEFAULT-BOUNDARY` at
  `physics.<n>.prescribed_electric_potential.<tag>`.
- **`capacitance_matrix`** (optional): `{"ground": [name, ...]}`. The ground names are names of
  `prescribed_electric_potential` and form the 0 V reference; the matrix conductors are the other
  names, in the order written. Column `j` is the solve with conductor `j` at 1 V and every other
  conductor and the ground at 0 V; entry `(i, j)` is the charge on conductor `i`. The potentials
  written in `prescribed_electric_potential` do not enter the matrix. The solve and the matrix share one
  factorization, so asking for the matrix costs little more than the solve.
- **`solver`** (optional): `"direct"` (default) or `"amg-pcg"`, galerkin's
  [iterative solve](../galerkin/electrostatics_3d.md#iterative-solve-amg-pcg), which needs `galerkin[amg]` and
  raises the limit from 100,000 to 1,500,000 mesh nodes. `mesh.element_count_limit`, 600,000 tetrahedra unless the
  document says otherwise, stops a mesh long before that, so a large document must raise it too. Up to 100,000 nodes an iteration that is not
  accepted is solved by the factorization, and the printed lines and the summary say so. Above that it is
  refused. A document without the key gives the same bits as before.

## Shared nodes: the order of `prescribed_electric_potential` decides

As in [2D](em_electrostatics2d.md), **a node that two names both hold takes the potential of the
name written first**; the later conductor leaves it out (galerkin refuses conductors that share a
node). The summary's `corner_nodes_taken_from` counts these nodes per name. A name left with no node
of its own is refused. Two names that share mesh faces are refused unless they give the same potential. The charge of nodes that two names hold at one potential is divided between them in proportion to
the area of their faces there (whole to the first name until 2026-12-23).

The gate registered for the division, equal values of two mirrored terminals within 0.1 %, is met in 2D (7e-5 at most).
In 3D it is **registered, not met**: two mirrored electrodes differ by 0.46 % at 0.25 mm and 0.28 % at 0.125 mm (27 % and
9 % before), on a tetrahedral mesh that is not itself mirrored.

**`W-POTENTIAL-JUMP`** (as in [2D](em_electrostatics2d.md)): two names at different potentials whose faces share an
edge have charges that grow without bound as the elements shrink; so do the stored energy and the largest |E|. The `capacitance_matrix` holds its conductors 1 V apart whatever potentials are written, so conductors of the
matrix that share an edge, with each other or with the ground, get the warning at `capacitance_matrix`. A common
vertex alone leaves the charge finite and gives none.

## Not taken in documents

These keys are refused by name (`E-CONTRACT`); use galerkin directly for them:
`free_charge_density`, `element_order` (P1 only), `open_boundary` and `plane` (the
[open-space solve](../galerkin/electrostatics_3d_open.md)), `reference_electric_potential` and a
`relative_permittivity` in the physics entry. Interior surfaces (zero-thickness sheets) are not taken
as conductors: a name must select exterior faces.

## Warning: a coarse mesh

**`W-FIELD-RESOLUTION`** (`mesh.element_size`): because of the mesh a conductor's charge, an entry of the capacitance matrix or the
stored energy is estimated to be off by more than 2 %. The message says which and by how much, and names an element size, one for each
shape with a size of its own. `--strict` ends with 3; once you have judged it, give the reason:
`"accept": {"W-FIELD-RESOLUTION": "only the ratio of two charges counts"}`. The estimate is that of
[electroquasistatics](em_electroquasistatic2d.md#warnings): the product of the errors of two solutions, one of them with a single
conductor at 1 V.

- **Flat electrodes** on an insulated face: the field is infinite along their edge, and the estimate is about half of the true error
  (0.28 to 0.91 times it, below). Errors of up to 3.5 % went untold there, and an independent review of 204 such documents, in
  which the estimate was 0.43 times the largest error or more, leaves room for 4.7 %. After the named element size about 3 % can be left. Give their
  edge smaller elements, or compare two meshes. The electroquasistatic documents use the same estimate; there this was not measured.
  Where a conductor meets an insulated face in nearly one plane (their normals within 45°), the warning and
  `estimated_mesh_error_of` now add how much larger the true error was in the documents measured: up to 2.4 times in 95 % of
  them and 2.6 in one with at least two elements across the electrode, and 3.2 and 32.7 times with fewer
  ([below](#the-rim-of-a-flat-electrode-2027-01-02)). Nothing else changes: the estimate and when the warning fires are as
  before. So a document with a flat electrode can be more than 2 % off without the warning, up to about 2 % × 3.2.
- It is an estimate, not a bound, and it does not see that flat faces change a curved body's volume: in that review 3.9 % on spheres went untold, and nothing over 5 %. Entries below 0.5 % of the largest of
  their kind are not judged, nor is the field at a point.
- **What it costs:** each conductor alone at 1 V, taken from the columns of a requested matrix, or solved with the factor at hand. The check took 0.04 to 0.6 times as long as a direct solve.
- **After an iteration** (`"solver": "amg-pcg"`) without a matrix, the conductors are iterated once more each, to a residual of 1e-2 only, in a third of the solve's iterations at most. That was enough for two and three conductors besides the
  ground. With seven, three or four and the energy were judged, depending on the mesh. The smallest charges come first, as their relative errors are the largest. **`W-CHARGE-NOT-JUDGED`** then names the others, and `--strict` ends with 3: **ask for the `capacitance_matrix`**, and all are judged. The check took 0.09 to 0.24 times
  as long as a solve with a matrix and 0.36 to 0.53 times as long as one without, from 17,000 to 210,000 nodes.
- The potential, charges and matrix are the same to the last bit as without the check, and they stand when it runs out of memory; `estimated_mesh_error_of` then says that nothing was estimated.

## Refusals

Before the solve: no `prescribed_electric_potential` (`E-KEY-MISSING`); an unknown boundary name
(`E-SELECTION-UNKNOWN`); an interior surface; a complex or tensor (`E-VALUE-FORM`) or non-positive
(`E-DOMAIN`) permittivity; a material that is neither local nor `"physmat:vacuum"`
(`E-MATERIAL-UNKNOWN`); a ground name that is not a conductor or is listed twice, or a ground that
leaves no matrix conductor; a component that is not `3d`; a study other than `{"type": "single"}`;
`results.plots`; `"solver": "amg-pcg"` without PyAMG (`E-CONTRACT`). After meshing: a mesh above 100,000 nodes (`E-MESH-COUNT` at `mesh.element_size`:
every solve factors the stiffness; above 1,500,000 with `"solver": "amg-pcg"`), a name that selects no face or none of its own, and galerkin's
own refusals at `physics.<n>` (`E-CONTRACT`) in its words.

## Results

`result_format` `em.electrostatics3d-result-v1`, `field_layout`
`em-electrostatics3d-p1-node-tet-regions-v1`. `fields.npz`:

| Array | Shape | Unit / meaning |
|---|---|---|
| `node_coordinates` | (N, 3) | m |
| `tetrahedra`, `tetrahedron_regions` | (T, 4), (T,) | connectivity; region index (`region_names` in the summary) |
| `electric_potential` | (N,) | V at the nodes |
| `electric_field` | (T, 3) | V/m per tetrahedron |
| `electric_flux_density` | (T, 3) | C/m² per tetrahedron (D = ε0 εr E) |
| `relative_permittivity` | (T,) | per tetrahedron |
| `capacitance` | (K, K) | F, with `capacitance_matrix` only |

The summary gives the mesh route, each region's material, volume and εr, each conductor's node count
and potential, `corner_nodes_taken_from`, the minimum and maximum potential, the largest |E|, the
`charge` on each conductor (C), the `stored_energy` (J), the largest error the mesh is estimated to leave
(`estimated_mesh_error`, relative, and `estimated_mesh_error_of`), and with `capacitance_matrix` the matrix
`capacitance` (`unit` F, `values` `[i][j]`), `capacitance_conductors`, `capacitance_ground` and `matrix_layout`.
With `"solver": "amg-pcg"` it gives `solver`: `requested`, `path` (`amg-pcg`, or `direct-fallback` when the solve
or a column of the matrix was factored), and the solve's `iterations` and `last_correction`. Studio's 3D run does not take these
documents (it refuses them by kind); they run headless (`results.plots` false).

## Validation (2026-12-16)

Registered before the implementation and before any measurement; `tests/simcase/test_em_electrostatics3d.py`.

| Check | Result |
|---|---|
| ES3-1: `run` against a direct galerkin call on the mesh `run` used, with the test's own arguments; SHA-256 of potential, E, D, εr, charges, stored energy and capacitance matrix | equal: both shipped documents (extrude and builder routes) |
| ES3-2: two-layer plate, 10 mm × 10 mm, 1 mm εr 2 under 2 mm εr 5, exact in P1 against C = ε0 A / (d1/ε1 + d2/ε2): charge, balance, energy, 1 × 1 matrix (1e-10 relative), nodal potential (1e-10 V0) | met: 2.1e-16, 2.5e-15, 2.3e-15, 2.3e-15; 5.9e-15 V (7,623 nodes) |
| ES3-3: concentric spheres a = 0.5 m, b = 1 m, εr 1, meshloom nested spheres, against C = 4π ε0 εr ab/(b − a): signed error > 0 at h = 0.1, 0.07, 0.05 m; order over the last two ≥ 1.8; finest error ≤ 2.5e-3; node counts those of galerkin's gate EC3; the solve's charge equal to C11 and balanced (1e-10) | met: +8.58e-3, +3.60e-3, +1.65e-3 with 3,701, 9,899 and 25,882 nodes (galerkin's EC3 values); orders 2.43 and 2.33; 28.5 s for the three sizes |
| ES3-4: each refusal, by code and path, the engine not called | met (15 cases) |
| ES3-5: `save` writes `summary.json`, `model.json`, `log.txt`, `fields.npz`, and refuses a second save into the same directory | met |

The mesh warning, registered before any run (2026-12-24). True values come from the same document with elements a half and a third of the size.
60 documents of one to three conductors (spheres, boxes, cylinders) in a box or of layered slabs, and 40 with one or two flat electrodes on an insulated floor.

| Check | Conductors with a volume, and slabs | Flat electrodes |
|---|---|---|
| Documents with a quantity more than 5 % off, silent before | 26 of 60 | 31 of 40 |
| ESM-1: each of them is warned | met: 26 of 26 | met: 31 of 31 |
| ESM-2: none is warned whose quantities are all less than 0.5 % off | met: 0 of 8 | no such document |
| ESM-3: where the error is over 1 %, the estimate is 0.5 to 2 times it in at least 85 % of the quantities | 343 of 407 (84.3 %), median 1.03 times: **registered, not met** | 74 of 183, median 0.47 times: **registered, not met** |
| ESM-4: the check takes at most as long again as the solve | met: median 0.42 times, at most 0.62 (as first written 1.6 and 1.9) | met: median 0.32 times, at most 0.55 (1.2 and 1.7) |

Of the other 64 quantities of the first sample the estimate is more than twice the error in 60, up to 3.2 times, and ten documents whose largest error is 0.9 to 1.9 % are warned as well. ESM-3 fails on flat electrodes because the field's singularity at their edge is not smooth from element to element, which the estimate assumes.

The time after an iteration was registered apart, before the check was made faster (2 to 7 flat electrodes, 17,000 to 210,000 nodes, median of three runs).

| Check | Result |
|---|---|
| ESM-5: after an iteration the check takes at most 0.5 times the solve | 0.09 to 0.24 with a matrix; without one 0.36 to 0.46 for two and three electrodes, but 0.47, 0.51 and 0.53 for seven: **registered, not met** |
| ESM-6: after a direct solve at most 1.2 times, 17,000 and 73,000 nodes | met: 0.04 to 0.36 |
| ESM-7: iterating to 1e-2 moves no estimate above 1 % by more than a tenth of itself, 40 documents with flat electrodes | met: 92 estimates, at most 2.6 % |
| ESM-8: the same document gives the same estimate, bit for bit | met: three runs each |

ESM-5 fails because the passes over the elements take time beside the iterations, which alone are counted. The third of the solve's iterations was chosen after these times were seen: with half of them the check with seven electrodes and no matrix took 0.56 to 0.61 times the solve.

### The rim of a flat electrode (2027-01-02)

Registered before the runs. On main, against the independent spectral reference (a Chebyshev basis over the edge
singularity and Fourier modes, extrapolated in the mode count) and, for strips across the whole width, an exact conformal
map.

- **The estimate is low at the rim.** On 52 strips it was 0.19 to 0.66 of the exact error (median 0.54). Those strips had
  1.3 to 10.9 elements across; nothing is known above about 11.
- **Two corrections were registered and stopped by their own rules** (**registered, not met**), so neither ships:
  - one factor on the estimate's part in the rim's elements: fitted on 12 strips, it ran from 1.77 to 5.84, more than
    the registered spread of 2;
  - a factor by elements across the electrode, 1.40 + 3.26/n: only 70.7 % of 41 strips fell within 1.25 times it, against
    the registered 90 %, and fewer on finer meshes.
- **How much larger the true error is**, measured on 77 documents (46 with one or two flat pads under one or two layers,
  31 with two pads 0.02 to 0.05 mm apart; a mix chosen by the study, not drawn from use; three more were refused by the
  element limit). Per document, the largest error over the estimate, over its quantities more than 1 % off:

| Elements across the electrode | Documents | 95th percentile | Largest | Median |
|---|---|---|---|---|
| at least two | 32 | 2.38 | 2.58 (a capacitance) | 1.77 |
| fewer than two | 45 | 3.19 | 32.64 (the charge of a less driven electrode) | 2.00 |

  A 95th percentile over so few documents rests on the largest three or four, so the largest is given beside it. The
  32.64 is a cancellation: the charge of the less driven pad of a close pair, the difference of two larger terms, 3.5 %
  off and estimated at 0.11 %. By kind, the largest was 32.64 for charges, 3.22 for diagonal entries, 2.87 for mutual
  entries and 3.22 for the energy.
- Every one of the 77 was warned, and none more than 5 % off went unwarned. Their errors were 4.1 % to 647 %, so this
  sample does not test documents between 2 % and 5 %.
- **The check of the rim** changes no number: potentials, charges, matrix, energy and the estimate were the same to the last
  bit as before on all 101 documents run (these, 12 void boxes standing from the floor, two electrodes covering the whole
  floor, two against a side wall, six spheres and cylinders, and both examples). The words appear on all 77 warned flat
  documents and on none of the others. Finding the rim took a median of 3 ms (largest 24 ms): 16 % of the check's own
  time in the median and 59 % at most, because the check itself is short on these small meshes (median 19 ms). The
  registered 5 % was **registered, not met**. It runs only when the warning is given.
- **Not covered:** rims on curved insulated faces (measured on plane faces only); thin plates standing free in a dielectric
  or at the interface of two; a rim where the dielectric changes; discs, which a document cannot yet place flush in an
  insulated face.

The positive sign of the ES3-3 error is not a theorem: the discretization raises C, while the faceted
spheres pull C both ways (a smaller inner sphere lowers it, a smaller outer one raises it). The criterion
rests on galerkin's EC3 measurements on the same meshes.

Not verified: Studio, installed wheels, macOS and Windows; meshes above 26,000 nodes with
the direct solve. With `"solver": "amg-pcg"` a two-layer document of 1,347,921 nodes, two matrix conductors, ran
in 127 and 134 s with its files saved, at 6.6 GiB (one thread, 2026-12-23).
