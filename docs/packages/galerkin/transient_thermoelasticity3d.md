# Quasistatic 3D thermoelasticity from a temperature history

**English** | [한국어](../../locales/ko/pages/packages/galerkin/transient_thermoelasticity3d.md)

Import `solve_thermoelasticity_history_3d` from
`galerkin.transient_thermoelasticity3d`. Supply finite, strictly increasing
`time` values in seconds with shape `(S,)` and finite, nonnegative
`temperature` values in kelvin with shape `(S, N)`. Every row follows the
node order of the same metre-based `Mesh3D`. A transient heat result can supply
its `time` and `temperature` arrays directly.

The material, support and load keywords follow the
[static 3D solver](thermoelasticity3d.md). Each sample is a separate elastic
equilibrium at its given temperature. The calculation assumes small strain and
quasistatic response. By default it solves every stored time, including the
initial time. An explicit `sample_indices` sequence takes distinct, strictly
increasing zero-based indices. To inspect a heater cycle, include the initial
row, the heater switch-off row, and one or more cooldown rows. The solver
validates the complete input history before solving the selected rows.

The result owns its selected `time` array in seconds, `sample_indices` tuple
and `steps` tuple of static elastic results. Each step reports displacement in
metres, dimensionless total strain, stress in Pa and nodal reactions in N.
Altering the original history after the call leaves the selected results intact.

The tests drive the actual elastic solver with an analytical heater-on/off
history. They compare fully clamped stress and nodal reactions with the
hydrostatic solution, and check free expansion and a two-material mesh with
nonuniform nodal temperatures.

## Bending and force during a heater pulse

Pass the thermal result's original split-node mesh and temperature history to
the mechanical solver. A mechanical bond enforces displacement continuity while
allowing different face temperatures. The stiffness factorization is shared
across selected times.

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
from galerkin.transient_heat3d import solve_transient_heat_3d

# a substrate and a heater that touch, each with its own nodes
bottom = box_mesh(0.01, 0.008, 0.0015, 10, 8, 3)
top = box_mesh(0.01, 0.008, 0.0005, 10, 8, 1)
shift = len(bottom.nodes)
mesh = Mesh3D(np.vstack([bottom.nodes, top.nodes + [0.0, 0.0, 0.0015]]), np.vstack([bottom.tets, top.tets + shift]),
              tagged_faces={**{f"substrate_{tag}": f for tag, f in bottom.tagged_faces.items()},
                            **{f"heater_{tag}": f + shift for tag, f in top.tagged_faces.items()}},
              regions=np.repeat([0, 1], [len(bottom.tets), len(top.tets)]), region_names=["substrate", "heater"])
heat = solve_transient_heat_3d(                            # the heater on, base held at 300 K
    mesh, thermal_conductivity={"substrate": 150.0, "heater": 20.0},
    volumetric_heat_capacity={"substrate": 1.6e6, "heater": 3.0e6}, time=np.linspace(0.0, 1.0, 33),
    initial_temperature=np.full(mesh.num_nodes, 300.0),
    prescribed_temperature={int(n): 300.0 for n in mesh.boundary["substrate_z0"]},
    heat_source_density={"substrate": 0.0, "heater": 5e7},
    thermal_contact_conductance={("heater_z0", "substrate_z1"): 5000.0})
expansion = {"substrate": 2.6e-6, "heater": 14e-6}
young, nu = {"substrate": 130e9, "heater": 70e9}, {"substrate": 0.28, "heater": 0.33}
clamp = {(int(n), axis): 0.0 for n in mesh.boundary["substrate_x0"] for axis in range(3)}
history = solve_thermoelasticity_history_3d(
    mesh, time=heat.time, temperature=heat.temperature, sample_indices=[0, 16, 32],
    stress_free_temperature=300., linear_expansion_coefficient=expansion,
    youngs_modulus=young, poisson_ratio=nu, prescribed_displacement=clamp,
    bonded_interfaces=[("heater_z0", "substrate_z1")],
)
heater_nodes = mesh.boundary["heater_z0"]
force_on_heater = history.steps[1].bond_force[heater_nodes]  # N per node, global xyz
```

The [bonded heater example](../../../examples/galerkin/bonded_heater_3d.py)
applies 1 V for 1 s (2 J), then follows 1 s of cooling. The 10 mm × 8 mm
substrate is 1.5 mm thick and carries a 0.5 mm heater. The substrate root is
clamped at x = 0. Its bottom is held at 300 K and the thermal contact
conductance is 5,000 W/(m² K). Assumed isotropic properties (substrate/heater)
are E = 300/130 GPa, ν = 0.22/0.28 and α = 7.0/2.6 × 10⁻⁶/K.

Tip displacement is the area mean of substrate end-face displacement along z,
positive toward the heater. The free heater has no external mechanical load,
so its whole-interface force sums to zero. The example reports the substrate
force on the heater over the **free-end half** of the bond (5 ≤ x ≤ 10 mm,
40 mm²). A node on the patch boundary contributes in proportion to its
tributary area inside the patch. Negative Fx points toward the clamp.
The heater side faces −z, so its signed normal force is −Fz. A negative
normal force means compression. The shear vector uses global coordinates.
The example reports all three moment components about the center of the
cut, (5, 4, 1.5) mm in the undeformed mesh.

From the repository root run the refined case with

```sh
python examples/galerkin/bonded_heater_3d.py --refined
```

With 138,240 linear tetrahedra and a 1/64 s time step, switch-off gives a
tip displacement of −0.4484 µm and an axial force of −1.8900 N. After 1 s of
cooling these reach −0.00910 µm and +0.00547 N. The smaller default example
uses 2,304 tetrahedra and a 1/16 s step and gives −0.3238 µm and −3.4207 N
at switch-off. Spatial refinement matters particularly for the interface force.

At switch-off the refined model gives −2.678 mN normal force and −0.3182 N·mm
moment about the transverse y-axis. After one second of cooling they reach
−0.06572 mN and +0.004345 N·mm. This sign change is about the same fixed point.
The geometry and loading are symmetric across the width. The smaller lateral
shear and x- and z-moments in the full-width table are sensitive to the
asymmetry of the tetrahedral mesh.

A separate uniform-heating benchmark checks two-layer beam theory. The
34,560-element mesh gives curvature within 1.36% and tip deflection within
1.26% of the analytical values. A constant-traction test recovers 24 N shear
and 64 N compression. A scikit-fem assembly with displacement constraints
enforced by independent Lagrange multipliers checks the example's displacement,
bond forces, reactions and per-body equilibrium during heating and cooling.

For a bond with finite normal and tangential stiffness, see [linear elastic interfaces](elastic_interface3d.md).
