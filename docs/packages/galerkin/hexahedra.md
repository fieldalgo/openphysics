# Hexahedral meshes: heat, elasticity, thermal stress and frequencies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/hexahedra.md)

[galerkin overview](overview.md)

`galerkin.hexahedra` solves steady heat conduction, isotropic small-strain elasticity, thermal stress and natural
frequencies on hexahedra. It has its own mesh classes and its own solvers: `Mesh3D`, `QuadraticMesh3D` and the
[tetrahedral solvers](elasticity3d.md) are unchanged and do not take these meshes. Import the
module explicitly; `galerkin` does not re-export it.

```python
import numpy as np
from galerkin.hexahedra import QuadraticHexMesh3D, box_hex_mesh, solve_elasticity_hex_3d

plate = box_hex_mesh(np.linspace(0, 50e-3, 11), np.linspace(0, 10e-3, 3), [0, 1e-3])
mesh = QuadraticHexMesh3D.from_mesh(plate)
clamped = {(int(node), axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
result = solve_elasticity_hex_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3,
                                 prescribed_displacement=clamped, traction={"z1": (0.0, 0.0, -1e3)})
print(f"{3 * mesh.num_nodes} displacement components, tip {result.displacement[:, 2].min():.3e} m")
```

## Mesh format

`HexMesh3D(nodes, hexes, boundary=None, regions=None, region_names=None, tagged_faces=None, interfaces=None)`:

| Field | Shape and type | Meaning |
|---|---|---|
| `nodes` | `(N, 3)` float | Coordinates in metres |
| `hexes` | `(H, 8)` int | Bottom face 0-1-2-3, counter-clockwise seen from above, then 4-5-6-7 above those: the corner order of VTK and Gmsh |
| `regions`, `region_names` | `(H,)` int, `list[str]` | Region of each cell; negative ids and ids without a name are refused |
| `tagged_faces` | `{name: (F, 4) int}` | Exterior faces listed around the face, wound outward; every exterior face is named exactly once |
| `boundary` | `{name: (n,) int}` | Node set of each name, derived from the faces when absent |
| `interfaces` | `{(a, b): (F, 4) int}` | Stored, not verified |

`check()` raises `MeshCheckError` listing every violation and `validate()` returns the list; the
solvers call `check`. A cell listed as its mirror image is turned. A cell whose Jacobian determinant
is not positive at its eight corners and 3 × 3 × 3 Gauss points is refused with the count. That is a
sample, not a proof for every point of the cell. The geometry of a cell is trilinear: its edges are
straight, its faces may be warped, and neighbours share the same face without a gap.

`QuadraticHexMesh3D.from_mesh(mesh)` adds one node per edge, face and cell on the same geometry (27
nodes a cell, in VTK's triquadratic order). Its `boundary[name]` holds every node of the named faces,
so supports and prescribed temperatures are written the same way for both meshes.

Two functions build meshes:

- `box_hex_mesh(x, y, z)`: a box between increasing coordinates, spaced as given; faces `x0` to `z1`.
- `extrude_quads(nodes, quads, z, *, cell_regions, region_names, sides, bottom, top, void)`: a plane
  quadrilateral mesh that you supply, extruded through levels. `cell_regions[q, layer]` is a region id,
  or -1 to leave the cell out.

Quadrilateral and hexahedral meshes are not generated automatically. The hexahedra of a Gmsh file read
by gmshio need no conversion of their order: drop unused nodes of `mesh.cells("hexahedron")` and pass the
array as `hexes`.

## Heat

`solve_steady_heat_hex_3d(mesh, *, thermal_conductivity, prescribed_temperature, heat_source_density,
inward_heat_flux, convection)` takes constants per region and constants per named face, with the units and signs
of [the tetrahedral solve](thermal3d.md). Cells are integrated with 2 × 2 × 2 (8 nodes) or
3 × 3 × 3 (27 nodes) Gauss points. `heat_flux` is the mean over each cell.

## Elasticity

`solve_elasticity_hex_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density,
traction)` has the inputs and signs of `solve_elasticity_3d`. The mesh decides the element:

**`HexMesh3D`, 8 nodes.** Each cell has nine incompatible displacement modes and three volumetric strains
that are eliminated cell by cell. They remove shear locking in bending and volumetric locking near a
Poisson ratio of 0.5, so that one straight-sided cell through a thin plate is enough.

> **Do not use tapered 8-node cells in bending.** On a 6 × 0.2 × 0.1 cantilever of six cells whose sides
> lean 45° in alternation, the tip deflects 4.7 % (load in the plane of the taper) and 3.0 % (load
> across it) of Timoshenko's value; straight cells give 98 %. The solver issues a `HexDistortionWarning`,
> with the number of cells, when a cell's bending distortion exceeds 0.2. The result is not changed.

The bending distortion is the largest, over ordered pairs of the cell's directions i and j, of
|c_ij · J_i| / |J_j|², where J_i is a column of the Jacobian at the centre and c_ij the coefficient of
ξ_i ξ_j in the geometry: how much opposite edges along i differ, times the length along i over the thickness
along j. It is zero for a parallelepiped. In 136 bars computed before the implementation, cells up to 0.1 kept at
least 97 % of the deflection of straight cells, cells between 0.1 and 0.2 at least 90 %, and cells above 0.6 as little
as 4 %. Warping of a face out of its plane is not counted and was not measured.

**`QuadraticHexMesh3D`, 27 nodes.** The dilatation in the volumetric term is projected, cell by cell, on
{1, x, y, z}. The basis is linear in the global coordinates, not in the cell's own: a basis in the cell's
coordinates fails the quadratic patch test on warped cells and is known to converge suboptimally on
general quadrilaterals (Boffi and Gastaldi, *Int. J. Numer. Meth. Fluids* 39(11), 2002, [doi:10.1002/fld.358](https://doi.org/10.1002/fld.358)).
On the cantilever above it gives 98 %.

`strain` and `stress` are the means over each cell of what the element works with, internal modes and projected
dilatation included. A mean leaves out the bending inside a cell: with n cells across a bending bar, about one part in n of
the largest bending stress, and all of it with one. `corner_stress` (H, 8, 3, 3) is the stress at the eight corners of
each cell, the trilinear field nearest to the element's Gauss points. It is exact in pure bending, and it is each cell's own:
neighbours are not averaged. At a clamped edge or a re-entrant corner, where the exact stress is infinite, it grows with refinement.

Up to 10,000 free unknowns, and for a body that reaches further from its supports than 3.5 times its
thickness, the system is factored; otherwise conjugate gradients accepted by a correction solve it, with the
factorization as the fallback ([the rule of the tetrahedral solve](elasticity3d.md#linear-solve)). From about 8 27-node or
16 8-node cells along the side of a cube on, and at least 3 or 5 cells through a plate, the factor is the Cholesky factor of
[3D elasticity](elasticity3d.md#linear-solve), and SuperLU's when that refuses the matrix. With 27-node cells this factor then also
comes before the iteration, if it holds at most 1e8 numbers (some 3 GiB for the whole solve; 113,715 unknowns of a bar
9 cells across hold 0.9e8). Smaller and thinner meshes are solved as before, bit for bit.

## Validation

The criteria were registered before the code. Tests: `tests/galerkin/test_hexahedra.py`,
`test_hexahedra_convergence.py` and `test_crosscheck_skfem_hexahedra.py`. "Warped" means that every interior node is
moved at random by up to 20 % of the spacing.

| Check | Registered | Measured |
|---|---|---|
| Linear fields on warped cells, heat and elasticity, both orders | solution 1e-12, stress and flux 1e-11 | met |
| Quadratic fields on warped 27-node cells: heat; elasticity at Poisson ratio 0.3 and 0.4999 | 1e-11 | met |
| Zero modes of 20 free warped cells | 6 elastic, 1 thermal | met |
| scikit-fem on the same discrete problem: heat with both orders; 27-node elasticity as a mixed form with discontinuous pressure; 8-node elasticity with the internal modes as unknowns, on parallelepipeds | 1e-10 | met |
| 8-node stiffness on warped cells against a second implementation in plain loops | 1e-12 | met |
| Layered wall with convection on both sides against the series resistance | 1e-10 | met |
| Three layers, one conducting far better: 1e6 to 1e12 times at either end, 1e6 and 1e9 in the middle; flux, reaction and temperature (added after the review of the first version, whose flux lost digits in the conductor) | 1e-10 | met |
| Force, moment and heat balance; the same model in micrometres | 1e-10 | met |
| One cell through a plate of length 50 times its thickness: 12 × 12 cells (8 nodes), 6 × 6 (27 nodes) on a quarter | displacement within 1 % in L2 | 0.46 %, 0.12 % |
| Tapered cantilever above, 27 nodes | 0.95 to 1.02 of Timoshenko | 0.980, 0.976 |
| Block at Poisson ratio 0.4999 and 0.49999, regular and warped | L2 error at most 3 times that at 0.3 | at most 1.29 (8 nodes), 1.22 (27) |
| Thick cylinder in plane strain at 0.4999, 16 × 16 cells on a quarter | L2 2 % (8 nodes), 0.5 % (27) | 0.22 %, 0.16 % |

Convergence is measured against exact three-dimensional solutions for a simply supported laminated plate under a
sinusoidal pressure and for conduction in a laminated slab, on a quarter of the plate, on regular meshes and on two
random warpings. Each entry is the smallest order over the meshes of its row.

| Case (length over thickness) | Registered: field, derivative | Regular | Warped |
|---|---|---|---|
| Plate 5, 27 nodes | 2.7, 1.8 | 2.99, 2.02 | 2.88, 1.97 |
| Plate 20, 27 nodes | 2.7, 1.8 | 3.08, 2.04 | 3.15, 1.99 |
| Slab 5, 27 nodes | 2.7, 1.8 | 2.98, 1.99 | 2.90, 1.95 |
| Slab 20, 27 nodes | 2.7, 1.8 | 2.99, 2.00 | 2.79, 1.91 |
| Plate 5, 8 nodes | 1.8, 0.9 | 1.94, 0.95 | 1.76, 0.88 (**registered, not met**) |
| Plate 20, 8 nodes | 1.8, 0.9 | 1.88, 0.899 (**the stress order is registered, not met**) | 1.41, 0.59 (**registered, not met**) |
| Slab 5, 8 nodes | 1.8, 0.9 | 2.01, 1.00 | 1.93, 0.98 |
| Slab 20, 8 nodes | 1.8, 0.9 | 2.04, 1.01 | 1.82, 0.84 (**the flux order is registered, not met**) |

These three rows pair a mesh of one or two cells per layer with one twice as fine. The layer interfaces stay plane, so the
coarse mesh is less distorted than the fine one and the pair understates the order. This was seen after the results. On a plate
and a slab of one material, where the meshes are alike, the same element gives 1.83 and 0.92 (plate 5), 1.81 and 0.89
(plate 20) and 1.95 and 0.96 (slab 20) at worst on warped meshes; those runs were not registered. On the regular plate of 20 the
stress order is 0.001 short with one cell per layer in the coarse mesh. The thresholds are unchanged.

**The Cholesky factor** (2026-12-24, criteria registered before the answers were compared). Whole solves against the former
ones, each in its own process with one BLAS thread, on two processor settings. The meshes for the times were not used to set the
limits; a first rule without the limit on thickness had failed on a plate two cells thick (0.85 times as fast).

| Check | Registered | Measured |
|---|---|---|
| Time, 12 meshes of 5,415 to 17,955 nodes that take the new factor and are not refused by it | none below 0.9 times as fast, median 1.5 | 1.18 to 3.7, median 1.8 |
| The same up to 7,000 nodes, 3 meshes | none below 0.95 | 1.18 to 1.8 |
| Peak memory where the former solve factored | at most 1.25 times | at most 0.99 times |
| Peak memory where it iterated | at most 4,096 MiB | up to 1.8 times (1.96 in the review's meshes); 2.56 GiB at 126,198 unknowns, near the limit |
| Memory of meshes above that limit, which are iterated as before; not registered | - | 1.06 to 1.09 times, 3 meshes to 201,720 unknowns |
| Time where the new factor is refused and SuperLU follows, from the independent review; not registered | - | 1.25 times the former in the median, 1.5 at most. It refused 41 of 62 problems made hard on purpose, most with Poisson ratios from 0.4999 on beside moduli 10^4:1 apart |
| Displacement against the former factor, 213 random problems on each setting (boxes to 300:1, moduli to 10^6.5:1, Poisson ratio to 0.4999) and the meshes above | 1e-9 of the largest | 9.4e-9 (**registered, not met**) |
| Displacement against the former iteration, 6 meshes | 1e-10 | 3.1e-13 |
| Backward error against the former iteration's, 2 cubes on each setting | no larger | 3.9e-16 against 2.1e-16 on one (**registered, not met**), the others no larger |
| Distance from an answer refined in extended precision, 84 problems on each setting | at most 2 times the former factor's | 1.3e-7 against 6.4e-8 (**registered, not met**); 7.8e-8 against 7.7e-8 |
| Problems refused by one solve only, of 250 with 37 mechanisms or nearly so | 0 | 0 |

The change against the former factor lies within the 1e-8 to which the solve itself accepts a correction. The larger backward
error is about one rounding of the arithmetic. The distances from the refined answer are largest in problems that leave the
former factor's answer as uncertain, to within a factor of about two.

## Compared with tetrahedra

The same grids, with each hexahedron cut into six tetrahedra for the P1 and ten-node solves of galerkin (one thread, Linux
x86_64, 4 cores, 2026-12-22; time is the median of three calls). The table gives the fewest unknowns and the shortest time,
each over the same list of grids, that reach a relative L2 error of 1 % in the displacement or temperature, or 5 % in the energy
norm; a dash means that no grid of at most 26,000 lattice unknowns did. "Better" was fixed before the run: at most half the
unknowns and no more time than P2 tetrahedra (for 8 nodes, than P1 and P2). The number after a case is its length over its
thickness. The comparison is a record, not an acceptance criterion.

| Case | Mesh | Target | P1 | P2 | 8 nodes | 27 nodes | 8 nodes better | 27 nodes better |
|---|---|---|---|---|---|---|---|---|
| Plate, 50 | regular | field 1 % | – | 5,184 / 0.208 | 864 / 0.027 | 576 / 0.015 | yes | yes |
| Plate, 50 | regular | energy 5 % | – | 9,216 / 0.471 | 1,536 / 0.041 | 2,160 / 0.070 | yes | yes |
| Plate, 50 | warped | field 1 % | – | 5,184 / 0.134 | 6,144 / 0.158 | 1,296 / 0.031 | no | yes |
| Plate, 50 | warped | energy 5 % | – | 9,216 / 0.305 | – | 2,304 / 0.068 | no | yes |
| Three layers, one 1/200 as thick | regular | field 1 % | – | 1,344 / 0.035 | 3,024 / 0.226 | 336 / 0.014 | no | yes |
| Three layers, one 1/200 as thick | regular | energy 5 % | – | 5,616 / 0.478 | – | 2,496 / 0.107 | no | yes |
| Three layers, one 1/200 as thick | warped | field 1 % | – | 1,344 / 0.039 | 3,024 / 0.163 | 336 / 0.016 | no | yes |
| Three layers, one 1/200 as thick | warped | energy 5 % | – | 5,616 / 0.446 | – | 2,496 / 0.117 | no | yes |
| Block, 3 | regular | field 1 % | – | 3,888 / 0.227 | 3,888 / 0.258 | 540 / 0.019 | no | yes |
| Block, 3 | regular | energy 5 % | – | 3,888 / 0.227 | – | 3,888 / 0.323 | no | no |
| Block, 3 | warped | field 1 % | – | 3,888 / 0.192 | 3,888 / 0.329 | 540 / 0.024 | no | yes |
| Block, 3 | warped | energy 5 % | – | 3,888 / 0.192 | – | 3,888 / 0.307 | no | no |
| Block, 3, Poisson ratio 0.4999 | regular | field 1 % | – | 3,888 / 0.258 | 3,888 / 0.257 | 540 / 0.026 | no | yes |
| Block, 3, Poisson ratio 0.4999 | regular | energy 5 % | – | 12,636 / 5.222 | – | 3,888 / 0.294 | no | yes |
| Block, 3, Poisson ratio 0.4999 | warped | field 1 % | – | 12,636 / 4.285 | 3,888 / 0.258 | 540 / 0.027 | yes | yes |
| Block, 3, Poisson ratio 0.4999 | warped | energy 5 % | – | – | – | 3,888 / 0.323 | no | yes |
| Heat, three layers | regular | field 1 % | 320 / 0.010 | 320 / 0.011 | 72 / 0.006 | 80 / 0.007 | yes | yes |
| Heat, three layers | regular | energy 5 % | – | 320 / 0.011 | 720 / 0.052 | 80 / 0.007 | no | yes |
| Heat, three layers | warped | field 1 % | 720 / 0.033 | 320 / 0.010 | 72 / 0.008 | 80 / 0.007 | yes | yes |
| Heat, three layers | warped | energy 5 % | – | 320 / 0.010 | 720 / 0.037 | 80 / 0.007 | no | yes |
| Heat, block | regular | field 1 % | 1,008 / 0.030 | 108 / 0.006 | 108 / 0.012 | 108 / 0.006 | no | no |
| Heat, block | regular | energy 5 % | – | 108 / 0.006 | 1,008 / 0.038 | 108 / 0.006 | no | no |
| Heat, block | warped | field 1 % | 1,008 / 0.043 | 108 / 0.009 | 108 / 0.009 | 108 / 0.006 | no | no |
| Heat, block | warped | energy 5 % | – | 1,008 / 0.040 | 1,008 / 0.063 | 108 / 0.006 | no | yes |

27-node cells are better in 19 of 24 rows and 8-node cells in 5. Where the hexahedra are not better:

- On a compact block, 27-node cells and ten-node tetrahedra have the same unknowns on the same grid and the hexahedral matrix
  is about twice as full: for 5 % in the energy norm they need the same 3,888 unknowns and 1.4 to 1.6 times the time.
- 8-node cells reach 5 % in the energy norm only on the regular plate and in heat, never with fewer unknowns than P2 outside that plate.
  They pay off for the deflection of a regular thin plate; warping removes the gain.
- Unstructured tetrahedral meshes were not compared, and times of a few hundredths of a second are dominated by overhead.

## Thermal stress and natural frequencies

`solve_thermoelasticity_hex_3d(mesh, *, temperature, stress_free_temperature, linear_expansion_coefficient, ...)`
adds an isotropic free expansion α (T − T_ref) to the elastic solve; the remaining arguments and the result
are those of `solve_elasticity_hex_3d`. `temperature` holds one value in K per node of the mesh, so the
temperature of the heat solve on the same mesh goes in as it is. A 27-node mesh also takes the
temperatures of its vertices alone. `strain` is the total strain, `stress` belongs to total minus free strain, and
`applied_force` holds the mechanical loads only.

```python
heat = solve_steady_heat_hex_3d(mesh, thermal_conductivity=20.0, prescribed_temperature=fixed)
warm = solve_thermoelasticity_hex_3d(mesh, temperature=heat.temperature, stress_free_temperature=293.15,
                                     linear_expansion_coefficient=1.2e-5, youngs_modulus=200e9, poisson_ratio=0.3,
                                     prescribed_displacement=clamped)
```

The temperature varies inside each cell. Its load also acts on the internal modes of 8-node cells, and in the volumetric
term of 27-node cells the expansion is projected like the dilatation. A mean temperature per cell would leave a false
stress of 0.22 E α ΔT in a body that bends freely under a linear temperature.

`solve_structural_modes_hex_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement,
mode_count=1)` returns the lowest undamped frequencies in Hz and modes of unit generalized mass, as
[the tetrahedral solve](structural_modes3d.md) does. The mass is consistent and integrated exactly; the internal modes of
8-node cells carry none. The supports must stop all rigid motions; a refusal names the free translations and rotations.
The computed frequency can lie on either side of the exact one: the internal modes and the projected dilatation lower it,
the discretization raises it.

### Validation of thermal stress and frequencies

The criteria were registered before the code and after an exploration, so the thresholds were chosen with some of the
results known. Tests: `tests/galerkin/test_hexahedra_thermoelastic.py`, `test_hexahedra_modes.py` and
`test_crosscheck_skfem_hexahedra.py`. ΔT is the largest temperature difference.

| Check | Registered | Measured |
|---|---|---|
| Uniform expansion of a free warped block; a clamped block | 1e-11 | met |
| Linear temperature in a free block: 8-node parallelepipeds, warped 27-node cells; Poisson ratio 0.3 and 0.4999 | 1e-11, 1e-8 | met |
| The same at a Poisson ratio of 0.499 on warped cells: mean stress over E α ΔT | 0.05 (8 nodes), 1e-9 (27) | 0.037, 1.4e-12 |
| Three layers with their own expansion coefficients, held sideways | 1e-10 | met |
| Bimetal strip at a Poisson ratio of 0 | 1 % (8 nodes), 0.1 % (27) | 2.4e-13, 3.3e-13 |
| scikit-fem on the same discrete problem: displacement; five frequencies with 27 nodes | 1e-10; 1e-9 | met |
| Total mass and moments of inertia of a warped box | 1e-12 | met |
| Force and moment balance; reference temperature, 1 µm against 1 m, 1 mm at 100 mm from the origin | 1e-10; 1e-9 | met |
| Order of the first plate frequency at a Poisson ratio of 0, length 5 times the thickness | 1.8 (8 nodes), 3.5 (27) | 1.98, 3.92 |
| Repeated frequencies of a square plate; mass orthogonality | 1e-9; 1e-10 | met |

Three axial modes of a rod of 16 cells, against the exact frequencies:

| Element | Registered | First | Second | Third |
|---|---|---|---|---|
| 8 nodes | 1 % | 0.040 % | 0.36 % | 1.007 % (**registered, not met**) |
| 27 nodes | 1e-5 | 6.4e-8 | 5.2e-6 | 4.0e-5 (**registered, not met**) |

The errors are the elements' known dispersion, (kh)²/24 and (kh)⁴/1440, to 3 %: the bounds asked more than that allows for the third mode.

First frequency of a simply supported laminate of two materials, against the exact three-dimensional value. The meshes are
quarters with (cells in the plane, cells per layer); the warped value is the worse of two random warpings.

| Case (length over thickness) | Mesh | Registered | Regular | Warped |
|---|---|---|---|---|
| 5, 8 nodes | (16, 4) | 5e-3 | 1.7e-3 | 2.7e-3 |
| 20, 8 nodes | (16, 4) | 5e-3 | 1.2e-3 | 7.91e-2 (**registered, not met**) |
| 5, 27 nodes | (4, 2) | 1e-4 | 1.5e-5 | 8.4e-5 |
| 20, 27 nodes | (8, 2) | 5e-4 | 7.1e-5 | 2.1e-4 |

Flat, warped 8-node cells are too stiff in bending, as in the elastic solve.

Thermal stress of the same laminate under a sinusoidal temperature, against an exact solution of conduction and elasticity
together. Each entry is the smallest order over the meshes of its row, displacement then stress.

| Case (length over thickness) | Registered | Regular | Warped |
|---|---|---|---|
| 5, 8 nodes | 1.8, 0.9 | 1.97, 0.96 | 1.93, 0.877 (**the stress order is registered, not met**) |
| 10, 8 nodes | 1.8, 0.9 | 1.96, 0.99 | 1.87, 0.82 (**the stress order is registered, not met**) |
| 20, 8 nodes | 1.8, 0.9 | 1.96, 1.01 | 1.86, 0.86 (**the stress order is registered, not met**) |
| 5, 27 nodes | 2.7, 1.8 | 3.13, 2.00 | 3.00, 1.94 |
| 20, 27 nodes | 2.7, 1.8 | 3.97, 2.03 | 3.89, 1.98 |

With the temperature of the hexahedral heat solve instead of the exact one the orders at length 5 are the same to 0.02. The
interfaces of the laminate stay plane, half the levels of the coarse mesh and a quarter of those of the fine one, so
the fine mesh is more distorted. From four to eight cells per layer the order is 0.97 (length 5, not registered).

### Thermal stress and frequencies compared with tetrahedra

As in [the comparison above](#compared-with-tetrahedra), on the same grids cut into tetrahedra: fewest unknowns and shortest time in seconds that reach the
target, over grids of at most 18,000 lattice unknowns (2026-12-23, one thread, Linux x86_64). Three layers of thickness 1, 0.02 and 1,
length 10 and 40 times the thickness, and a block of one material; the frequency is the first one. For P2 frequencies both times are given, of
`solve_prestressed_modes_3d` without a load and of the same matrices in the eigensolver that the hexahedra use; the faster one is
judged. A frequency counts only if every finer grid also meets the target. "Better" again means at most half the unknowns and no more
time. This is a record, not an acceptance criterion.

| Case | Mesh | Target | P1 | P2 | 8 nodes | 27 nodes | 8 nodes better | 27 nodes better |
|---|---|---|---|---|---|---|---|---|
| Three layers, 10 | regular | displacement 1 % | – | 3,024 / 0.092 | 1,728 / 0.094 | 1,344 / 0.064 | no | yes |
| Three layers, 10 | regular | stress 5 % | – | 5,376 / 0.336 | 1,728 / 0.094 | 1,344 / 0.064 | yes | yes |
| Three layers, 10 | warped | displacement 1 % | – | 3,024 / 0.108 | 3,072 / 0.160 | 1,344 / 0.057 | no | yes |
| Three layers, 10 | warped | stress 5 % | – | 5,376 / 0.302 | 6,912 / 0.457 | 1,344 / 0.057 | no | yes |
| Three layers, 40 | regular | displacement 1 % | – | 5,376 / 0.478 | 1,728 / 0.122 | 1,344 / 0.078 | yes | yes |
| Three layers, 40 | regular | stress 5 % | – | 12,096 / 1.038 | 3,072 / 0.161 | 1,344 / 0.078 | yes | yes |
| Three layers, 40 | warped | displacement 1 % | – | 12,096 / 0.921 | – | 3,024 / 0.151 | no | yes |
| Three layers, 40 | warped | stress 5 % | – | – | – | 5,376 / 0.355 | no | yes |
| Block, 3 | regular | displacement 1 % | – | 540 / 0.021 | 1,701 / 0.075 | 540 / 0.021 | no | no |
| Block, 3 | regular | stress 5 % | – | 3,888 / 0.268 | 3,888 / 0.316 | 540 / 0.021 | no | yes |
| Block, 3 | warped | displacement 1 % | – | 540 / 0.019 | 1,701 / 0.113 | 540 / 0.018 | no | no |
| Block, 3 | warped | stress 5 % | – | 3,888 / 0.227 | – | 540 / 0.018 | no | yes |
| Three layers, 10 | regular | frequency 1 % | – | 1,344 / 0.066, 0.053 | 756 / 0.032 | 336 / 0.026 | no | yes |
| Three layers, 10 | regular | frequency 0.1 % | – | 5,376 / 0.895, 0.618 | – | 1,344 / 0.075 | no | yes |
| Three layers, 10 | warped | frequency 1 % | – | 3,024 / 0.236, 0.182 | 3,072 / 0.183 | 1,344 / 0.089 | no | yes |
| Three layers, 10 | warped | frequency 0.1 % | – | 12,096 / 1.785, 1.544 | – | 1,344 / 0.089 | no | yes |
| Three layers, 40 | regular | frequency 1 % | – | 5,376 / 0.716, 0.574 | 768 / 0.046 | 1,344 / 0.070 | yes | yes |
| Three layers, 40 | regular | frequency 0.1 % | – | – | 6,912 / 0.696 | 3,024 / 0.230 | yes | yes |
| Three layers, 40 | warped | frequency 1 % | – | 12,096 / 1.699, 1.420 | – | 5,376 / 0.644 | no | yes |
| Three layers, 40 | warped | frequency 0.1 % | – | – | – | 12,096 / 1.951 | no | yes |
| Block, 3 | regular | frequency 1 % | – | 540 / 0.040, 0.018 | 1,701 / 0.115 | 540 / 0.032 | no | no |
| Block, 3 | regular | frequency 0.1 % | – | 3,888 / 0.667, 0.351 | – | 540 / 0.032 | no | yes |
| Block, 3 | warped | frequency 1 % | – | 540 / 0.026, 0.018 | 1,701 / 0.176 | 540 / 0.044 | no | no |
| Block, 3 | warped | frequency 0.1 % | – | 3,888 / 0.310, 0.312 | – | 540 / 0.044 | no | yes |

27-node cells are better in 20 of 24 rows and 8-node cells in 5. Where they are not:

- On the compact block, P2 tetrahedra reach 1 % with the same 540 unknowns, and their frequency in about half the time.
- 8-node cells are better only on regular laminates, and mainly on the thin one. On warped thin laminates they do not reach
  any of the targets, and nowhere on the block are they better than P2.

## Limits

- Isotropic materials, constant per region; linear problems. No material data that depend on
  temperature, transient or prestressed solve, damping, free bodies, bonded interfaces, contact,
  radiation, derivatives with JAX or PyTorch, AMG preconditioner, section or bond resultants. Meshes that mix
  hexahedra with other cells are not supported, and Studio does not use this module. simcase documents of
  [three types](../simcase/mechanics_elasticity3d.md#hexahedra) do, on grids of boxes.
- 8-node elastic cells are far too stiff in bending when tapered (above), whatever the warning's limit lets pass.
- **Warped 8-node cells give a false thermal stress.** In a free body under a linear temperature, which has none, cells whose nodes
  were moved by 20 % of the spacing had 0.05 to 0.07 E α ΔT at points inside them at a Poisson ratio of 0.3, and means of up to
  0.030. Close to 0.5 the values inside grow with the bulk modulus (5 E α ΔT at 0.499) and the means stay at 0.04, then up to 0.18
  at 0.4999. 27-node cells are exact there: use them on warped meshes.
- 8-node frequencies of flat warped cells are too high: 7.9 % for a plate 20 times as long as thick with 16 × 16 × 8 cells on a
  quarter, against 0.02 % for 27-node cells with the same unknowns.
- The rounding of static solves is corrected, reported and refused as for tetrahedra ([rounding in slender
  bodies](elasticity3d.md#rounding-in-slender-bodies)): bars 3000 times as long as thick keep the ratio to beam theory
  they have at 1000 within 5e-5 (Poisson ratio 0). Double precision ends at a length that depends on the cells, the supports,
  the unit, the processor and the Poisson ratio. In one sample of random lengths with six OpenBLAS kernels ([a second one](elasticity3d.md#rounding-in-slender-bodies)
  has shorter ones) the shortest bar of 27-node cells refused was 4187 times as long as thick at a Poisson ratio of 0 to 0.45 and 2787 at 0.49; of 8-node cells, 8878 at 0, 7474
  at 0.3, 5966 at 0.45 and 3995 at 0.49. For 27-node cells at 0.49 the criterion that nothing up to 3000 is refused is
  **registered, not met**, and beyond these lengths so is the criterion that metres and millimetres are decided alike.
  Accepted answers were up to 6.6e-5 off.
- **Frequencies of very slender or thin bodies are refused**, however well they are supported: "structural eigenpair residual
  exceeds 1e-6". Bars 100 times as long as thick were solved and bars of 200 refused; plates of 100 were solved and plates of 300
  refused. The residual is measured against forces that are much smaller than the stiffness there, so rounding alone fails it.
  Ten-node tetrahedra (`solve_prestressed_modes_3d`) are refused at the same sizes. Use [frames of beams](frame3d.md) or
  [shells](shell.md) there.
- 27-node cells lose accuracy on stronger tapers too: with the sides leaning 63° over the thickness of the same
  cantilever, the deflection is 92 % of Timoshenko's.
- Curved boundaries are approximated by straight-sided cells for both orders.
- Mean stresses are cell averages; near a Poisson ratio of 0.5 only the thick cylinder's mean stress was checked (within
  5.5e-4 of the pressure with 8 nodes, 1.0e-5 with 27).
- Heat on regions of very different conductivity: a good conductor that holds a prescribed node or faces convection keeps the
  digits of its flux (within 1e-10 at a conductivity ratio of 1e-12, tested; within 2e-11 at 1e-16). A conductor between two
  insulators, with no prescribed node or convection of its own, loses them: its flux was off by up to 5e-13 at 1e-9, 4e-10 at 1e-10,
  3e-8 at 1e-11 and 3e-6 at 1e-12, without a warning, and the heat balance refused 1e-13. The tetrahedral solve gives errors of
  the same size on the same grid.
- In heat, two bodies that touch only along an edge or at a corner are solved as one body through their shared nodes, as on
  tetrahedra. The heat rate through such a contact depends on the mesh and the element order and has no limit to
  rely on: for two cubes with a common edge, 0.31, 0.24 and 0.20 W with 1, 2 and 4 cells a side (8 nodes). Elasticity refuses
  a body held only by such a contact.
- On 27-node cells 100 times as wide as thick at a Poisson ratio of 0.49999, the smallest elastic eigenvalue of a warped cell's
  stiffness is of the size of rounding (2e-14 of the largest, and 3e-15 in a second sample), so it cannot be told from a zero
  mode in double precision. At 0.4999 it is 2e-13, at 0.3 2.5e-10.
- Measured on Linux x86_64 only.

## Strong convection on coarse meshes

On coarse meshes near an edge where the surface temperature jumps, the heat through a convective or radiating face is
the larger error: +8.6 % at h dx/k = 1 and above +100 % at 50 in every engine measured, with or without a
temperature out of bounds. This solve issues `galerkin.TemperatureBoundWarning` after the solve and records
`temperature_bounds` on its result; no number changes. The measured table, the advice (h dx/k of about 1 or less
near an edge where the surface temperature jumps), the causes and the limits are in
[Steady 2D boundary heat flux and convection](thermal_flux_robin.md).
