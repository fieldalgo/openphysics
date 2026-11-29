# Internal section forces and moments in a 3D solid

**English** | [한국어](../../locales/ko/pages/packages/galerkin/solid_section3d.md)

Call `result.section_resultant` to cut a solved solid with a plane in its undeformed coordinates. The result includes area (m²), centroid (m), total force (N), axial force, shear force vector, total moment (N·m), bending moment vector and signed torsional moment. The method works for linear and ten-node static solids, each selected thermoelastic snapshot, and saved samples of the linear transient structural solver.

### Choose the section and the sign

`position` is a point on the plane in metres. The nonzero vector `outward_normal` is normalized. The retained piece is on the **negative** side of the plane. A positive `normal_force` pulls that piece in tension. `tangential_force` is the in-plane component. The integrated traction is **σn**, where **σ** is the local Cauchy stress and **n** the section normal.

The moment is the integral of **(x − o) × (σn)**. Its origin **o** defaults to `position`. Use `moment_origin` to select e.g. a shaft axis or the centre of a face. The projection of the total moment along **n** is the signed scalar `torsional_moment`; the remaining vector is `bending_moment`. For bending about the area centroid, first read `cut.centroid` and then use it as `moment_origin`.

```python
import numpy as np
from galerkin import QuadraticMesh3D, box_mesh
from galerkin.elasticity3d import solve_elasticity_3d

solid = QuadraticMesh3D.from_mesh(box_mesh(.01, .002, .001, 4, 2, 2))
fixed = {(int(node), axis): 0.0 for node in solid.boundary["x0"] for axis in range(3)}
response = solve_elasticity_3d(
    solid, youngs_modulus=70e9, poisson_ratio=0.0, prescribed_displacement=fixed,
    traction={"x1": [1e5, 0., 0.]},
)
cut = response.section_resultant(
    position=[.005, .001, .0005], outward_normal=[1., 0., 0.],
    moment_origin=[.005, 0., 0.],
)
np.testing.assert_allclose(cut.force, [.2, 0., 0.], atol=1e-12)
np.testing.assert_allclose(cut.bending_moment, [0., .0001, -.0002], atol=1e-13)
```

In this 10 × 2 × 1 mm bar the uniform 100 kPa traction on the 2 mm² end face transmits 0.2 N. Measuring about a corner produces bending moments of +0.1 and −0.2 N·mm. About the section centroid the total moment is zero.

### Material regions, faces and time

Use `regions="heater"` or a sequence of named materials to restrict the section. A triangle entirely on the plane is counted from the element on the negative side, including at material boundaries. Reversing the normal on such a face selects the opposite stress trace. A plane touching only an edge or vertex has zero area and raises an error.

The integration uses pointwise stresses and the actual clipped triangles or quadrilaterals. It retains the variation of thermal stress within the element. Across element boundaries the two finite-element stress traces can differ. A time-history step provides its own section result. For a mechanical transient, pass `sample_index` equal to an original time index saved by the solve. This integrates elastic stress at that instant. Inertial body forces and Rayleigh damping may also contribute to the free body's balance.

### Heater at switch-off

```sh
python examples/galerkin/elastic_interface_heater_3d.py --quadratic --refined --section
```

The free half of the heater starts at x = 5 mm. Its cut has outward normal **−x**. The example compares stress on this cut with the load transferred through the bottom bond, using a common moment origin (5, 4, 1.5) mm. With no body force or other mechanical load on this piece, the two resultants should balance in the continuum.

| Time | Cut force Fₓ (N) | Bond force Fₓ (N) | Cut transverse moment (N·mm) | Bond transverse moment (N·mm) |
| --- | ---: | ---: | ---: | ---: |
| 1 s, power off | +0.52452 | −0.52063 | +0.030480 | −0.029577 |
| 2 s, after cooling | −0.003012 | +0.003027 | −0.003186 | +0.003187 |

The 4,608-element model uses linear vertex temperatures and quadratic displacements. At switch-off, the unbalanced transverse moment is +0.000903 N·mm, 3.05% of the bond moment. The coarser 864-element example gives 8.08%. With 11,520 elements the cut and bond moments are +0.030242 and −0.029661 N·mm, a 1.96% imbalance. The cut force and bond force along x sum to +0.00237 N (0.45% of the bond shear). The independently evaluated cut and bond fields provide a check on mesh resolution. [Quadratic heater convergence](quadratic_elasticity3d.md)

## Check changes across meshes

Pass solutions of the same problem on successively finer meshes to `check_section_mesh_convergence_3d`. Use the same material and loading, displacement order, region, geometry and time integration. Tetrahedron counts must increase. Check that refinement actually resolves the cut and that its area and centroid represent the same physical section.

```python
from galerkin.section_convergence3d import check_section_mesh_convergence_3d

# Three solved thermal histories, from coarse to fine, all storing input step 64.
report = check_section_mesh_convergence_3d(
    [coarse, medium, fine], sample_index=64,
    position=(.005, .004, .0015), outward_normal=(-1., 0., 0.), regions="heater",
    relative_tolerance=.02, force_tolerance=1e-3, moment_tolerance=1e-7,
)
bend = report.loads["bending_moment_y"]
print(report.time, report.element_counts, bend.values, bend.unit)
print(bend.absolute_changes, bend.relative_changes, bend.last_two_within_tolerance)
```

The same function accepts static results and individual thermoelastic snapshots with `sample_index` omitted. With full thermal or mechanical histories it checks that the stored index denotes the same physical time on every mesh. Individual snapshots require the caller to select corresponding times. `report.sections` retains each cut's area, centroid and resultant.

Read signed Cartesian components using `force_x`, `tangential_force_z`, `moment_z` or `bending_moment_y`; each vector supports x, y and z. The scalar names are `normal_force` and `torsional_moment`. Adjacent values give an absolute change in N or N·m and a fractional change relative to the magnitude of the finer value. A zero finer value gives `None` for the fraction. For a force or moment tolerance in SI, each pair passes when its absolute change is at most the absolute tolerance plus the relative tolerance times the magnitude of the finer value. With only a relative tolerance, the absolute allowance is zero. With no applicable tolerance, the trend reports measurements only. The last-two flag requires two consecutive comparisons and is `None` for fewer than three meshes.

Run the three-mesh heater example from the repository root:

```sh
python examples/galerkin/section_load_convergence_3d.py
```

| Time | Cut bending moment, 864 → 4,608 → 11,520 tetrahedra (N·mm) | Adjacent changes | Finest free-body imbalance |
|---|---|---|---|
| Switch-off, 1 s | +0.03151633 → +0.03048039 → +0.03024171 | 3.3987% → 0.7893% | 1.9583% |
| After cooling, 2 s | −0.00317428 → −0.00318564 → −0.00323320 | 0.3565% → 1.4711% | 0.0713% |

The example uses 2% relative tolerance plus 0.0001 N·mm for moments. Only the final switch-off pair meets that criterion. Both cooling pairs meet it. Free-body imbalance compares the cut and joint loads within one mesh using `abs(cut + joint) / abs(joint)`. These diagnostics measure sensitivity to spatial resolution and load balance. Estimating the remaining error also requires a reference or further refinement. [Interpreting convergence](../../validation/convergence.md)
