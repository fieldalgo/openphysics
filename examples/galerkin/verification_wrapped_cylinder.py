# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A metal cylinder wrapped with fibres, under pressure and heating (NAFEMS R0031, test 2).

An isotropic cylinder (23 to 25 mm) carries a layer wound around it (25 to 27 mm) and is 200 mm long with free ends. Case 1 is
an inner pressure of 200 MPa; case 2 adds a temperature rise of 130 K. Hoop stresses at mid-length of the NAFEMS report R0031 (issue 2,
2001) as quoted by the Abaqus Benchmarks Guide 2016, 4.9.2. For case 2 at r = 25 mm in the winding that guide prints 1096 MPa and another
published model of the test 1056 MPa, so that value has no verdict here and is left out of the list.

``exact`` is a closed form of a long cylinder with free ends (every layer in generalized plane strain), written for this example.

    python examples/galerkin/verification_wrapped_cylinder.py [--quick | --smoke]
"""
import numpy as np

from galerkin.anisotropic_material import (isotropic_elasticity_tensor, orthotropic_elasticity_tensor, rotate_elasticity_tensor,
                                           rotate_expansion_tensor)
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
from verification_common import run

TITLE = "NAFEMS R0031 test 2: wrapped thick cylinder"
#: case: (pressure in Pa, temperature rise in K)
CASES = {"pressure": (200e6, 0.0), "pressure and heating": (200e6, 130.0)}
#: point: (layer, radius in mm)
POINTS = {"metal, r = 23": (0, 23.0), "metal, r = 25": (0, 25.0), "winding, r = 25": (1, 25.0), "winding, r = 27": (1, 27.0)}
PUBLISHED = {"pressure": (1565.0, 1430.0, 875.0, 759.0), "pressure and heating": (1381.0, 1260.0, None, 936.0)}
REFERENCE = {f"{case}: {point}": (value, "MPa") for case, row in PUBLISHED.items() for point, value in zip(POINTS, row) if value}
LADDER = (1, 2, 4)                          # cells through each layer
CI_LADDER = LADDER[:1]
RADII, HALF_LENGTH = (0.023, 0.025, 0.027), 0.100
METAL = isotropic_elasticity_tensor(youngs_modulus=2.1e11, poisson_ratio=0.3)
#: material axes: 1 around the cylinder, 2 along the radius, 3 along the axis
WINDING = orthotropic_elasticity_tensor(youngs_modulus=(1.3e11, 5e9, 5e9), poisson_ratio=(0.25, 0.25, 0.0), shear_modulus=(1e10, 1e10, 5e9))
METAL_EXPANSION, WINDING_EXPANSION = np.array([2e-5, 2e-5, 2e-5, 0, 0, 0]), np.array([3e-6, 2e-5, 2e-5, 0, 0, 0])


def exact(case):
    """Hoop stress in MPa at POINTS for u_r = A r^k + B r^-k + (D e_z + F) r in every layer."""
    pressure, rise = CASES[case]
    layers = []
    for c, a in ((METAL, METAL_EXPANSION), (WINDING, WINDING_EXPANSION)):
        k, bound = np.sqrt(c[0, 0]/c[1, 1]), c[:3, :3] @ a[:3]*rise
        gap = c[1, 1] - c[0, 0]
        axial, thermal = (0.0, 0.0) if abs(k - 1) < 1e-9 else ((c[0, 2] - c[1, 2])/gap, (bound[1] - bound[0])/gap)
        layers.append((k, axial, thermal, c[:3, :3], bound))

    def at(layer, r):
        """Rows (A, B, e_z, 1) of u_r and of the hoop, radial and axial stress."""
        k, axial, thermal, c, bound = layer
        u = np.array([r**k, r**-k, axial*r, thermal*r])
        slope = np.array([k*r**(k - 1), -k*r**(-k - 1), axial, thermal])
        strain = np.array([u/r, slope, [0, 0, 1.0, 0]])
        return u, c @ strain - np.outer(bound, [0, 0, 0, 1.0])
    a, b, c = RADII
    x, w = np.polynomial.legendre.leggauss(20)
    pick = lambda i, row, sign=1.0: sign*np.concatenate([np.zeros(2*i), row[:2], np.zeros(2 - 2*i), row[2:]])
    rows = [pick(0, at(layers[0], a)[1][1]), pick(0, at(layers[0], b)[0]) + pick(1, at(layers[1], b)[0], -1.0),
            pick(0, at(layers[0], b)[1][1]) + pick(1, at(layers[1], b)[1][1], -1.0), pick(1, at(layers[1], c)[1][1]),
            sum(pick(i, at(layers[i], r)[1][2], q*r*(hi - lo)/2) for i, (lo, hi) in enumerate(((a, b), (b, c)))
                for r, q in zip((lo + hi)/2 + (hi - lo)/2*x, w))]
    rows = np.array(rows)
    right = -rows[:, 5] - np.array([pressure, 0, 0, 0, 0])
    size = np.abs(rows[:, :5]).max(axis=0)
    level = np.abs(rows[:, :5]/size).max(axis=1)
    unknown = np.linalg.solve(rows[:, :5]/size/level[:, None], right/level)/size
    return {point: float(at(layers[i], r*1e-3)[1][0] @ [*unknown[2*i:2*i + 2], unknown[4], 1.0])/1e6 for point, (i, r) in POINTS.items()}


def quarter(n):
    """A quarter of the circle and half the length, with n cells through each layer."""
    radius = np.concatenate([np.linspace(RADII[0], RADII[1], n + 1), np.linspace(RADII[1], RADII[2], n + 1)[1:]])
    around, along = 8*n, 4*n
    box = box_mesh(1.0, 1.0, 1.0, 2*n, around, along)
    i, j, k = (np.rint(box.nodes*(2*n, around, along)).astype(int)).T
    r, angle, z = radius[i], j*np.pi/2/around, HALF_LENGTH*(k/along)**1.5
    nodes = np.column_stack([r*np.cos(angle), r*np.sin(angle), z])
    nodes[np.abs(nodes) < 1e-12] = 0.0
    return Mesh3D(nodes, box.tets, tagged_faces=box.tagged_faces)


def solve(n):
    linear = quarter(n)
    mesh = QuadraticMesh3D.from_mesh(linear)
    centre = linear.nodes[linear.tets].mean(axis=1)
    layer = (linear.nodes[linear.tets][:, :, :2]**2).sum(axis=2).min(axis=1) > (RADII[1]*(1 - 1e-6))**2
    stiffness, expansion = np.tile(METAL, (len(centre), 1, 1)), np.tile(METAL_EXPANSION, (len(centre), 1))
    angle = np.arctan2(centre[:, 1], centre[:, 0])
    for t in np.flatnonzero(layer):
        c, s = np.cos(angle[t]), np.sin(angle[t])
        axes = np.array([[-s, -c, 0.0], [c, -s, 0.0], [0.0, 0.0, 1.0]])       # around, inwards, along
        stiffness[t] = rotate_elasticity_tensor(elasticity_tensor=WINDING, orientation=axes)
        expansion[t] = rotate_expansion_tensor(linear_expansion_coefficient=WINDING_EXPANSION, orientation=axes)
    # the symmetry planes: x = 0, y = 0 and the mid-length z = 0
    held = {(int(i), axis): 0.0 for axis in range(3) for i in np.flatnonzero(np.abs(mesh.nodes[:, axis]) < 1e-9)}
    near = centre[:, 2] < linear.nodes[linear.nodes[:, 2] > 1e-9, 2].min()
    radius = np.hypot(*centre[:, :2].T)
    values = {}
    for case, (pressure, rise) in CASES.items():
        result = solve_thermoelasticity_3d(
            mesh, elasticity_tensor=stiffness, linear_expansion_coefficient=expansion, temperature=np.full(len(mesh.nodes), 300.0 + rise),
            stress_free_temperature=300.0, prescribed_displacement=held, traction={'x0': lambda points, normals: -pressure*normals})
        s, c = np.sin(angle), np.cos(angle)
        hoop = result.stress[:, 0, 0]*s*s + result.stress[:, 1, 1]*c*c - 2*result.stress[:, 0, 1]*s*c
        for point, (i, r) in POINTS.items():
            mine = near & (layer == bool(i))
            # element stresses carried to the surface of the layer; in the winding they do not follow a straight line
            for degree, name in ((2, ""), (1, ", straight line")):
                values[f"{case}: {point}{name}"] = float(np.polyval(np.polyfit(radius[mine]*1e3 - r, hoop[mine], degree), 0.0)/1e6)
    return values


if __name__ == '__main__':
    run(globals())
    for case in CASES:
        print(f"closed form, {case}:", {point: round(value, 1) for point, value in exact(case).items()})
