# Linear elastic interfaces in 3D

**English** | [한국어](../../locales/ko/pages/packages/galerkin/elastic_interface3d.md)

Use a finite interface stiffness when two solids can move slightly relative to
one another while remaining bonded. Supply two scalar stiffnesses per pair of
matching, independently numbered exterior triangle meshes. The same options
are available in static elasticity, prescribed-temperature thermoelasticity and
each sampled step of a quasistatic temperature history.

```python
import numpy as np
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh

# a substrate and a heater that touch, each with its own nodes
bottom = box_mesh(0.01, 0.008, 0.0015, 10, 8, 3)
top = box_mesh(0.01, 0.008, 0.0005, 10, 8, 1)
shift = len(bottom.nodes)
mesh = Mesh3D(np.vstack([bottom.nodes, top.nodes + [0.0, 0.0, 0.0015]]), np.vstack([bottom.tets, top.tets + shift]),
              tagged_faces={**{f"substrate_{tag}": f for tag, f in bottom.tagged_faces.items()},
                            **{f"heater_{tag}": f + shift for tag, f in top.tagged_faces.items()}},
              regions=np.repeat([0, 1], [len(bottom.tets), len(top.tets)]), region_names=["substrate", "heater"])
young, nu = {"substrate": 130e9, "heater": 70e9}, {"substrate": 0.28, "heater": 0.33}
clamp = {(int(n), axis): 0.0 for n in mesh.boundary["substrate_x0"] for axis in range(3)}
pair = ("heater_z0", "substrate_z1")
elastic_interface = dict(
    interface_normal_stiffness={pair: 4.8e12},      # Pa/m
    interface_tangential_stiffness={pair: 1.6e12},  # Pa/m
)
result = solve_elasticity_3d(
    mesh, youngs_modulus=young, poisson_ratio=nu, prescribed_displacement=clamp,
    traction={"heater_z1": (0.0, 0.0, -1e5)}, **elastic_interface,
)
load = result.bond_resultant(pair[0], position=(0.005, 0.004, 0.0015))
```

For a point on side A, let **n** be the outward normal and
**g** = **u**<sub>B</sub> − **u**<sub>A</sub> be the displacement of the
opposite point relative to it. The traction on A is
**t** = Kₙ(**g** · **n**)**n** + Kₜ[**g** − (**g** · **n**)**n**].
The other side receives the opposite traction. The stored elastic energy per
unit area is **g** · **t** / 2. The two positive finite stiffnesses have units
of pressure per length. The law acts in both tension and compression and gives
the same tangential stiffness in both in-plane directions. Mechanical stiffness
and thermal contact conductance are independent inputs.

A thin isotropic layer of thickness *h* and shear modulus *G* has Kₜ = G/h
under uniform shear. If both in-plane strains are restrained, its normal
modulus is *M* = E(1 − ν)/[(1 + ν)(1 − 2ν)] and Kₙ = M/h. The numbers above
assume *h* = 25 µm, *E* = 100 MPa and ν = 0.25. These are example inputs.
The interface stores only the energy associated with the displacement jump.
For lateral stretching, a temperature gradient through the adhesive or local
three-dimensional stresses within it, mesh the layer as a solid.

Pass the same ordered tag pairs in both stiffness mappings. Give separate tags
to disjoint perfect and elastic interfaces. Each connected assembly requires
supports that restrain its six rigid motions. For perfectly continuous
displacements use `bonded_interfaces`. The finite law models reversible
deformation up to the point where the assumed linear relationship applies.
Damage initiation, strength and crack growth need further constitutive data.

The `bond_force` array gives forces at the original nodes in N. On a planar
finite-stiffness tag, `bond_resultant` integrates the solved linear traction
over exactly the triangles you select. The consistent load at vertex *i* of
a triangle of area *A* is *A*(2**t**ᵢ + **t**ⱼ + **t**ₖ)/12. Summing those
loads and their moments gives the force and moment for that patch. It also
lets you measure finite interface loads at junctions. For perfect bonds only
the net constrained nodal forces are available. The [perfect-bond patch
guide](thermoelasticity3d.md#force-and-moment-on-a-planar-patch) describes
how those forces are assigned to partial faces.

The same thin-layer stiffness approximation is described in the
[COMSOL structural mechanics theory guide](https://doc.comsol.com/6.4/doc/com.comsol.help.sme/sme_ug_theory.06.068.html).

## Checks and heater example

In two uniformly loaded three-dimensional coupons, a resolved 25 µm solid
layer with the properties above and its zero-thickness equivalent gave the
same end displacements to numerical precision. A confined normal load of
−0.5 MPa produced −0.107861 µm total displacement, and a uniform shear load
of +0.2 MPa produced +0.129409 µm. These are checks of the two modes used to
calibrate the law. For nonuniform bending, refining from 96 to 6,144
tetrahedra reduced the displacement error from 15.28% to 1.45% and the
interface-opening error from 6.95% to 0.87% against a manufactured solution.

Run the [heater example](../../../examples/galerkin/elastic_interface_heater_3d.py)
to compare a finite interface to a perfect bond under the same thermal history.

```sh
python examples/galerkin/elastic_interface_heater_3d.py --refined
```

One volt is applied for one second, supplying 2 J, followed by one second
of cooling. The substrate is clamped at its x = 0 face. Relative displacement
is heater minus substrate. Positive axial slip points toward the free tip
and positive normal displacement opens the interface. Force and moment are
exerted on the free-end 40 mm² of the heater. A negative normal force means
compression. The transverse moment acts about the cut center (5, 4, 1.5) mm.
The coarse tutorial mesh can give the opposite sign of this small moment.

| Model and time | Tip z (µm) | Axial slip (nm) | Normal opening (nm) | Axial force (N) | Normal force (mN) | Transverse moment (N·mm) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Finite, switch-off at 1 s | −0.37602 | +8.63698 | +0.005416 | −0.55277 | +1.03990 | −0.01655 |
| Perfect, switch-off at 1 s | −0.44843 | 0 | 0 | −1.89002 | −2.67755 | −0.31822 |
| Finite, 2 s | −0.00955 | −0.03953 | +0.000154 | +0.00253 | +0.02959 | +0.00361 |
| Perfect, 2 s | −0.00910 | 0 | 0 | +0.00547 | −0.06572 | +0.00434 |

The table uses 138,240 linear tetrahedra and 1/64 s time steps. At switch-off
a separate quadratic solve with 72,618 mechanical degrees of freedom gave
−0.38643 µm, −0.52137 N, +0.88827 mN and −0.02975 N·mm for finite-interface
tip displacement, axial force, normal force and moment. The corresponding
differences were about 2.7%, 6.0%, 17% and 44%. The small moment is
particularly sensitive to spatial resolution. On the quadratic mesh, a
separate integral of the stress on the heater cut gave −0.02973 N·mm.
Refining the independent model to 165,750 degrees of freedom changed its
switch-off axial force by 0.005%, moment by 0.029% and normal force by 1.13%.

An independent quadratic brick mesh with 23,166 displacement degrees of
freedom gave −0.029731 N·mm at switch-off, within 0.023% of the finest
quadratic tetrahedra at the same 1/64 s thermal step. Integrating the positive
and negative contributions separately gave +0.13653 and −0.16626 N·mm on the
brick mesh. Their cancellation makes the net moment sensitive to the spatial
distribution of opening. On an intermediate linear mesh, replacing the
temperature field with element averages of an independent through-thickness
temperature solution changed the moment by only 0.000035 N·mm. Using a continuous-time thermal solution on the
brick mesh gave −0.02935 N·mm, a 1.3% change from the fixed-step calculation.

A separate heater model resolves the assumed 25 µm adhesive with two quadratic
elements through its thickness. With matched adherend meshes, the resolved
layer changed the switch-off tip by 0.14%, axial force by 4.3% and transverse
moment by 18% relative to the zero-thickness model. The comparison held each
adherend's temperature history fixed in its own thickness coordinates and
set the layer's thermal expansion to zero. It isolates the mechanical effect
of representing the layer explicitly. A footprint refinement changed the
resolved-layer tip by 0.82%, larger than the 0.14% difference between models
on the compared mesh.

The [quadratic solid example](quadratic_elasticity3d.md) compares local moments obtained with ten-node tetrahedra under the same heating and cooling cycle.
