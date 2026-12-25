# 3D thermoelasticity with a prescribed temperature

**English** | [한국어](../../locales/ko/pages/packages/galerkin/thermoelasticity3d.md)

Pass the nodal temperature array in K from the same metre-based `Mesh3D` to
`galerkin.thermoelasticity3d.solve_thermoelasticity_3d`. The array has shape
`(N,)` and follows mesh node order. `stress_free_temperature` is a scalar in K.
Both temperatures are finite and nonnegative. Each of
`linear_expansion_coefficient` (1/K), `youngs_modulus` (Pa) and
`poisson_ratio` can be a scalar or a mapping over the material region names.
The expansion coefficient may be signed.

An anisotropic solid takes `elasticity_tensor` instead of the two moduli, and six expansion components
([anisotropic solids](anisotropic_elasticity3d.md)).

The P1 mean temperature on each tetrahedron is the average of its four nodal
values. The local free strain is α(mean(T) − Tref) times the identity. The
elastic solver computes stress from total strain minus this free strain.
`prescribed_displacement` maps `(node, component)` to metres.
`body_force_density` (N/m³) and tagged `traction` (Pa) use the elastic
solver's conventions. Traction is the total physical stress times the outward normal.

A property that depends on temperature can be given per element instead.
`youngs_modulus` (and `poisson_ratio`) may also be a `(T,)` array, one value per
tetrahedron in `mesh.tets` order, positive and finite. On linear tetrahedra,
`thermal_strain` (`(T,)`, dimensionless) gives each tetrahedron its isotropic
free strain directly and replaces α(mean(T) − Tref). This is how a caller
applies the integral of an instantaneous expansion coefficient from Tref, or a
modulus evaluated at each tetrahedron's mean temperature. The temperatures are
still required and checked. A quadratic mesh refuses `thermal_strain`.
`section_resultant` integrates the stress of the given strain, constant in each tetrahedron; before 2026-12-23
it used α(T − Tref) there instead, which was wrong whenever the two differ. A
`thermal_strain` equal to α(mean(T) − Tref), formed as galerkin forms it, gives
the same result to the bit.

To solve one body at several temperatures, build
`galerkin.thermoelasticity3d.ThermoelasticOperator3D(mesh, youngs_modulus=..., poisson_ratio=...,
prescribed_displacement=..., ...)` once. It takes the arguments of `solve_thermoelasticity_3d` without the
thermal ones. Then call `solve(temperature=..., stress_free_temperature=..., linear_expansion_coefficient=...,
thermal_strain=None)` for each temperature field. Each call returns what `solve_thermoelasticity_3d` returns
for the same arguments, to the bit. The operator is assembled and its supports checked once. On the direct path
(at most 10,000 free unknowns, or a body reaching far from its supports) it is also factored once. Above that,
each call is iterated as a new solve would be, and a direct factorization, once a call needs it, is kept for
the later calls. Use it when only the temperature or the thermal strain changes between solves. A changed
modulus, Poisson ratio, support or load needs a new operator.

`first_pause=(iterations, decide)` is the question of `solve_elasticity_3d`
([3D elasticity](elasticity3d.md#one-question-at-a-fixed-iteration-first_pause)), taken by
`solve_thermoelasticity_3d` and `ThermoelasticOperator3D` on a `Mesh3D`. `decide(norms, target)` is asked once, at
that iteration of the first conjugate-gradient run; `True` factors the system there, before any AMG rescue, and
anything else lets the run go on to the same iterations and bits as without the question. An operator asks at every
call that iterates: a call answered `True` uses the factorization the operator keeps (built at the first such
answer, or at the first call that needed it), and no answer is carried over to the next call.

`ThermoelasticOperator3D(..., reuse_factorization=True)` uses a kept factorization at once: once the operator keeps
one, every later call is solved by it without iterating first, and is not asked (`solver_path`: no preconditioner,
0 iterations, factorized). A later call whose iteration would have gone to the factorization keeps its bits. One
whose iteration would have been accepted differs from `solve_thermoelasticity_3d` within that iteration's tolerance,
5 × 10⁻¹⁴ of the largest displacement on the test layer (the test bounds it at 10⁻⁸). The default, `False`, is the behaviour above.

The elastic result provides displacement `(N, 3)` in metres and element
total strain and stress `(T, 3, 3)`. These are symmetric tensors with physical
shear strain and tension-positive stress in Pa. The support reactions are in N.

The independent checks use a free uniform expansion, a fully fixed unit
tetrahedron with hydrostatic stress −E α ΔT/(1 − 2ν), and support reactions
equal to volume times stress acting on each barycentric basis gradient. The
tests also cover zero temperature rise and signed region-specific expansion.

Four-node tetrahedra are too stiff for a slender or thin solid: with fewer than 6 across the thickness, deflections come out
too small and frequencies too high, and the solver [warns](slender_solid3d.md).

## Perfect mechanical bonds

Pass `bonded_interfaces=[("heater_z0", "substrate_z1")]` for two matching
triangulated surfaces with separate node numbers. The bond enforces the same
three displacement components at each pair of coincident nodes. Each solid
keeps its own temperatures and expansion coefficient. A finite thermal contact
conductance can therefore sustain a temperature jump across a mechanical bond.

The result's `bond_force` array has shape `(N, 3)` in newtons. Each vector is
the force that the bond exerts on that solid at the original node. For a
two-sided interface the corresponding vectors sum to zero. At a junction the
vector gives the combined force of all bonds on that node. To measure load
transferred to one solid, sum on that side over the region of interest, keeping
the sign of each component. `reaction_force` gives the external support force.
Omitting the bonds returns `None` for `bond_force`.

Prescribe a displacement component on at most one node of each tied group.
A support on one side then carries the external reaction for that component.
Use exterior, unbonded faces for applied tractions. This model assumes a
permanent bond with no slip or opening. Predicting failure requires a separate
interface constitutive law and strength data.

### Force and moment on a planar patch

Choose the side on which you want the load. For the 10 mm heater, the
triangles between midspan and the tip form a patch on its bottom face. The
mesh has a row of edges at midspan. The reference point below is the center
of the cut in the original geometry, in metres.

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

# a substrate and a heater that touch, each with its own nodes
bottom = box_mesh(0.01, 0.008, 0.0015, 10, 8, 3)
top = box_mesh(0.01, 0.008, 0.0005, 10, 8, 1)
shift = len(bottom.nodes)
mesh = Mesh3D(np.vstack([bottom.nodes, top.nodes + [0.0, 0.0, 0.0015]]), np.vstack([bottom.tets, top.tets + shift]),
              tagged_faces={**{f"substrate_{tag}": f for tag, f in bottom.tagged_faces.items()},
                            **{f"heater_{tag}": f + shift for tag, f in top.tagged_faces.items()}},
              regions=np.repeat([0, 1], [len(bottom.tets), len(top.tets)]), region_names=["substrate", "heater"])
result = solve_thermoelasticity_3d(
    mesh, temperature=np.full(mesh.num_nodes, 350.0), stress_free_temperature=300.0,
    linear_expansion_coefficient={"substrate": 2.6e-6, "heater": 14e-6},
    youngs_modulus={"substrate": 130e9, "heater": 70e9}, poisson_ratio={"substrate": 0.28, "heater": 0.33},
    prescribed_displacement={(int(n), axis): 0.0 for n in mesh.boundary["substrate_x0"] for axis in range(3)},
    bonded_interfaces=[("heater_z0", "substrate_z1")])

tag = "heater_z0"
faces = mesh.tagged_faces[tag]
rows = np.flatnonzero(mesh.nodes[faces, 0].min(axis=1) >= 0.005)
load = result.bond_resultant(tag, face_indices=rows, position=(0.005, 0.004, 0.0015))
print(load.area, load.normal_force, load.tangential_force, load.moment)
```

Omit `face_indices` to select the entire tag. Indices are distinct zero-based
row numbers in that tag's triangle array. The tag must be planar and have a
consistent outward normal. Triangles touching a junction shared by multiple
bonds cannot identify the load from an individual partner.

| Field | Meaning | Unit |
| --- | --- | --- |
| `area` | Area of the selected triangles | m² |
| `force` | Total force exerted on the selected solid, in global coordinates | N |
| `outward_normal` | Unit vector pointing out of this solid | 1 |
| `normal_force` | Dot product of force and outward normal. Positive is tension | N |
| `tangential_force` | Force minus its normal component, in global coordinates | N |
| `moment` | Right-handed moment about `position`, in global coordinates | N m |

Each node contributes the fraction of its incident tagged triangle area
that falls inside the patch. The weighted force acts at the original node
position. With the same reference point, complementary patches add to the
full discrete force and moment. Moving the point by **d** changes the moment
by **−d × force**. On the opposite side of the same two-body patch, the force,
normal and moment reverse and the scalar normal force keeps its sign.

For varying traction the patch boundary splits nodal forces, so check mesh
convergence for the quantity of interest. In a linear-pressure benchmark the
errors at 6,144 tetrahedra were 0.97% for half-face normal force and 0.40%
for its moment. These totals describe transferred load. A peak interfacial
stress or a debonding load requires additional analysis.

For a bond with finite normal and tangential stiffness, see [linear elastic interfaces](elastic_interface3d.md).
