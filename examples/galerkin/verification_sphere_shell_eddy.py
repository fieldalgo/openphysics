# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Eddy currents in a hollow sphere: a variant of TEAM workshop problem 6.

A sphere shell between 50 and 55 mm with 5e8 S/m stands in a uniform field of 1 T peak at 50 Hz (TEAM workshop problem 6; the
document gives the problem, not its results). galerkin's axisymmetric solver has no input for an applied field, so this is a
variant: a thin spherical layer of current at 0.5 m, growing like sin(theta), makes the uniform field inside a flux wall at 0.55 m.

The reference is this script's own closed form. Every layer carries A = f(R) sin(theta), and f is a combination of the
modified spherical Bessel functions of order 1 in the shell and of R and 1/R^2 elsewhere. ``exact(wall=False)`` is the open
problem of the document.

    python examples/galerkin/verification_sphere_shell_eddy.py [--quick | --smoke]
"""
import numpy as np
from scipy.constants import mu_0

from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
from galerkin.mesh import Mesh
from verification_common import run

TITLE = "Variant of TEAM problem 6: hollow sphere in a uniform field"
INNER, OUTER, SHEET, SHEET_END, WALL = 0.050, 0.055, 0.500, 0.510, 0.550
CONDUCTIVITY, OMEGA, FIELD = 5e8, 2*np.pi*50.0, 1.0
REFERENCE_KIND = "closed form"
LADDER = (2, 4, 8)                          # elements through the shell
CI_LADDER = LADDER[:2]


def bessel(radius, inner=INNER, sigma=CONDUCTIVITY):
    """Two solutions in the conductor and their derivatives: e^(+-k R) (k R -+ 1)/(k R)^2, scaled at the inner radius."""
    k = np.sqrt(-1j*OMEGA*mu_0*sigma)       # A varies as exp(-i omega t)
    x = k*radius
    grow, fall = np.exp(k*(radius - inner)), np.exp(-k*(radius - inner))
    return (np.array([grow*(x - 1)/x**2, fall*(x + 1)/x**2]),
            np.array([grow*(x**2 - 2*x + 2)/x**3, -fall*(x**2 + 2*x + 2)/x**3])*k)


def exact(wall=True, inner=INNER, outer=OUTER, sigma=CONDUCTIVITY):
    """Loss (W), total hoop current (A, complex) and field at the centre (T, complex) for an applied field FIELD, and the
    current density of the sheet that makes it. With wall=False the space is open."""
    # f: a R inside; b, c in the shell; d R + e/R^2 outside. The applied part is FIELD R/2.
    p, q = bessel(inner, inner, sigma)
    s, t = bessel(outer, inner, sigma)
    # the wall sends back a field e/R^2 -> e (1/R^2 - R/WALL^3), as the sheet's own field is counted with the wall
    back = -1.0/WALL**3 if wall else 0.0
    system = np.array([[inner, -p[0], -p[1], 0], [1, -q[0], -q[1], 0],
                       [0, s[0], s[1], -(outer**-2 + outer*back)], [0, t[0], t[1], -(-2*outer**-3 + back)]], dtype=complex)
    a, b, c, _ = np.linalg.solve(system, [0, 0, FIELD*outer/2, FIELD/2])
    x, w = np.polynomial.legendre.leggauss(40)
    radius = (inner + outer)/2 + (outer - inner)/2*x
    f = np.array([bessel(r, inner, sigma)[0] @ (b, c) for r in radius])
    w = w*(outer - inner)/2
    loss = 0.5*sigma*OMEGA**2*8*np.pi/3*np.sum(w*radius**2*np.abs(f)**2)
    current = 1j*OMEGA*sigma*2*np.sum(w*radius*f)            # over the half plane, sin(theta) integrates to 2
    # a current J0 sin(theta) dr at r makes f = mu_0 J0 dr (1 - (r/WALL)^3) R/3 inside it; integrated over the layer
    layer = (SHEET_END - SHEET - (SHEET_END**4 - SHEET**4)/(4*WALL**3))/3
    return loss, current, 2*a, FIELD/2/(mu_0*layer)


REFERENCE = {name: (value, unit) for name, value, unit in zip(
    ("loss", "current", "phase of the current", "field at the centre", "phase of the field"),
    (lambda e: (e[0], abs(e[1]), np.degrees(np.angle(e[1])), abs(e[2]), np.degrees(np.angle(e[2]))))(exact()),
    ("W", "A", "deg", "T", "deg"))}


def upper_half(n):
    """The upper half of the meridian plane, r and z >= 0, in rings; n elements through the shell."""
    size = (OUTER - INNER)/n
    grow = lambda a, b: np.geomspace(a, b, max(2, int(np.ceil(np.log(b/a)/np.log(1 + 0.6/n)))) + 1)[1:]
    radii = np.concatenate([np.linspace(0.0, INNER, 5*n + 1)[1:], INNER + size*np.arange(1, n + 1), grow(OUTER, SHEET),
                            np.linspace(SHEET, SHEET_END, n//2 + 1)[1:], np.linspace(SHEET_END, WALL, 2*n + 1)[1:]])
    m = 12*n
    theta = np.linspace(0.0, np.pi/2, m + 1)
    ring = np.column_stack([np.sin(theta), np.cos(theta)])
    ring[0], ring[-1] = (0.0, 1.0), (1.0, 0.0)
    nodes = np.vstack([[(0.0, 0.0)], (radii[:, None, None]*ring).reshape(-1, 2)])
    node = lambda i, k: 1 + i*(m + 1) + k
    k = np.arange(m)
    triangles, regions = [np.column_stack([np.zeros(m, int), node(0, k), node(0, k + 1)])], [np.zeros(m, int)]
    for i in range(len(radii) - 1):
        a, b, c, d = node(i, k), node(i + 1, k), node(i + 1, k + 1), node(i, k + 1)
        triangles += [np.column_stack([a, b, c]), np.column_stack([a, c, d])]
        regions += [np.full(2*m, 1 if INNER - 1e-9 < radii[i] < OUTER - 1e-9 else
                            2 if SHEET - 1e-9 < radii[i] < SHEET_END - 1e-9 else 0)]
    last = len(radii) - 1
    edges = {'wall': np.column_stack([node(last, k), node(last, k + 1)])}
    return Mesh(nodes, np.vstack(triangles), {'wall': np.unique(edges['wall'])}, edges, regions=np.concatenate(regions),
                region_names=['air', 'shell', 'sheet'])


def solve(n):
    mesh = upper_half(n)
    strength = exact()[3]

    def sheet(r, z):                        # called with one point of every triangle at a time
        return np.where(mesh.regions == 2, strength*r/np.hypot(r, z), 0.0)

    centre = np.hypot(*mesh.nodes[mesh.triangles].mean(axis=1).T)
    result = solve_axisymmetric_eddy_current(
        mesh, frequency=OMEGA/(2*np.pi),
        electrical_conductivity={'air': 0.0, 'shell': CONDUCTIVITY, 'sheet': 0.0},
        coils={'unused': ('sheet', 1)}, current={'unused': 0.0},        # the solver wants a coil; it carries nothing
        current_density=sheet, prescribed_magnetic_vector_potential={'wall': 0.0})
    shell = mesh.regions == 1
    current = 2*np.sum((result.current_density*mesh.areas())[shell])          # both halves
    middle = centre < 0.2*INNER
    field = np.mean(result.magnetic_flux_density[middle, 1])
    return {"loss": float(2*result.joule_power), "current": float(abs(current)),
            "phase of the current": float(np.degrees(np.angle(current))), "field at the centre": float(abs(field)),
            "phase of the field": float(np.degrees(np.angle(field)))}


if __name__ == '__main__':
    run(globals())
    loss, current, field, _ = exact(wall=False)
    print(f"open space, as in the document: loss {loss:.4f} W, current {abs(current):.2f} A, field {abs(field):.6f} T")
