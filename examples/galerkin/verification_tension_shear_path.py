# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Plastic strain under tension followed by a change of direction between tension and shear (Code_Aster SSNP14 and SSNP15).

A point is loaded along straight lines in the plane of tensile and shear stress, through A (151.2, 93.1), B (257.2 or 257.3, 33.1) and
C (259.3, 0) MPa. The metal (E = 195 GPa, nu = 0.3, yield stress 181 MPa, tangent modulus 1930 MPa) hardens either
isotropically or kinematically. Published strains: Code_Aster validation manual V6.03.015 (isotropic, analytical) and V6.03.014
(kinematic, results of that program with about 30 steps on a line; the documentation page shows what they rest on).
The path bends at A, so that the plastic flow turns.

Both solvers get the stress as tractions with a load path of its own for tension and for shear. ``exact`` integrates the rate
equations without any finite element.

    python examples/galerkin/verification_tension_shear_path.py [--quick | --smoke]
"""
import numpy as np

from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.plasticity3d import solve_j2_plasticity_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from verification_common import run

TITLE = "Plastic flow on a bent path of tension and shear"
YOUNG, POISSON, YIELD, TANGENT = 195e9, 0.3, 181e6, 1930e6
HARDENING = YOUNG*TANGENT/(YOUNG - TANGENT)
PATH = {"isotropic": np.array([(0, 0), (151.2, 93.1), (257.2, 33.1)])*1e6,
        "kinematic": np.array([(0, 0), (151.2, 93.1), (257.3, 33.1), (259.3, 0)])*1e6}
PUBLISHED = {"isotropic": {"A": (1.4830e-2, 1.3601e-2, 2.0547e-2), "B": (3.5265e-2, 2.0471e-2, 4.2329e-2)},
             "kinematic": {"A": (1.48297e-2, 1.36014e-2), "B": (4.066e-2, 1.978e-2), "C": (4.4103e-2, 1.8913e-2)}}
QUANTITIES = ("strain xx", "strain xy", "plastic strain")
REFERENCE = {f"{law}, {point}: {name}": (value, "") for law, points in PUBLISHED.items() for point, row in points.items()
             for name, value in zip(QUANTITIES, row)}
LADDER = (25, 50, 100)                      # load steps on each line
CI_LADDER = LADDER[:2]


def exact(law, steps=4000):
    """Strains at the corners of the path from the rate equations (classical Runge-Kutta)."""
    deviator = lambda s: np.array([2*s[0]/3, -s[0]/3, -s[0]/3, s[1]])       # xx, yy, zz, xy
    dot = lambda a, b: a[:3] @ b[:3] + 2*a[3]*b[3]
    norm = lambda a: np.sqrt(1.5*dot(a, a))

    def rate(stress, push, plastic, p):
        """d(plastic strain)/dt and dp/dt while the stress moves with the velocity ``push``."""
        centre = 2*HARDENING/3*plastic if law == "kinematic" else np.zeros(4)
        size = YIELD if law == "kinematic" else YIELD + HARDENING*p
        gap = deviator(stress) - centre
        flow = 1.5*gap/max(norm(gap), 1.0)
        speed = max(0.0, dot(flow, deviator(push)))/HARDENING if norm(gap) >= size*(1 - 1e-6) else 0.0
        return speed*flow, speed

    plastic, p, rows = np.zeros(4), 0.0, []
    for start, end in zip(PATH[law][:-1], PATH[law][1:]):
        if not start.any():                 # the first line is radial: elastic up to the yield stress
            reach = min(1.0, YIELD/norm(deviator(end)))
            start = reach*end
        push = end - start
        for k in range(steps):
            t, h = k/steps, 1.0/steps
            a = rate(start + t*push, push, plastic, p)
            b = rate(start + (t + h/2)*push, push, plastic + h/2*a[0], p + h/2*a[1])
            c = rate(start + (t + h/2)*push, push, plastic + h/2*b[0], p + h/2*b[1])
            d = rate(start + (t + h)*push, push, plastic + h*c[0], p + h*c[1])
            plastic = plastic + h/6*(a[0] + 2*b[0] + 2*c[0] + d[0])
            p += h/6*(a[1] + 2*b[1] + 2*c[1] + d[1])
        rows.append((end[0]/YOUNG + plastic[0], end[1]*(1 + POISSON)/YOUNG + plastic[3], p))
    return {f"{law}, {point}: {name}": float(value) for point, row in zip("ABC", rows) for name, value in zip(QUANTITIES, row)}


def solve(steps):
    mesh = QuadraticMesh3D.from_mesh(box_mesh(1.0, 1.0, 1.0, 1, 1, 1))
    corner = lambda *point: int(np.argmin(np.linalg.norm(mesh.nodes - point, axis=1)))
    origin, x, y, z = corner(0, 0, 0), corner(1, 0, 0), corner(0, 1, 0), corner(0, 0, 1)
    # six supports that only stop the rigid motion; the cube turns with its x axis
    held = {(origin, 0): 0.0, (origin, 1): 0.0, (origin, 2): 0.0, (x, 1): 0.0, (x, 2): 0.0, (y, 2): 0.0}
    unit = {"tension": {"traction": {'x1': (1.0, 0, 0), 'x0': (-1.0, 0, 0)}},
            "shear": {"traction": {'x1': (0, 1.0, 0), 'x0': (0, -1.0, 0), 'y1': (1.0, 0, 0), 'y0': (-1.0, 0, 0)}}}
    values = {}
    for law, path in PATH.items():
        stress = np.vstack([start + (end - start)*np.arange(1, steps + 1)[:, None]/steps for start, end in zip(path[:-1], path[1:])])
        case = dict(youngs_modulus=YOUNG, poisson_ratio=POISSON, yield_stress=YIELD, prescribed_displacement=held, load_cases=unit,
                    load_factors={"tension": stress[:, 0], "shear": stress[:, 1]})
        if law == "isotropic":
            result = solve_j2_plasticity_3d(mesh, isotropic_hardening_modulus=HARDENING, **case)
        else:
            result = solve_chaboche_plasticity_3d(mesh, back_stress_modulus=(HARDENING,), back_stress_recovery=(0.0,), **case)
        for point, level in zip("ABC", range(steps - 1, len(stress), steps)):
            u = result.displacement_history[level]
            row = (u[x, 0] - u[origin, 0], (u[y, 0] + u[x, 1])/2, result.equivalent_plastic_strain_history[level].mean())
            values |= {f"{law}, {point}: {name}": float(value) for name, value in zip(QUANTITIES, row)}
    return values


if __name__ == '__main__':
    run(globals())
    for law in PATH:
        print(f"rate equations, {law}:", {name.split(', ')[1]: float(f"{value:.6g}") for name, value in exact(law).items()})
