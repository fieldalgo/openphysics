# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit dynamics with rigid contact: the runs too long for CI and the K2-a cause checks
(docs/packages/galerkin/explicit_dynamics3d.md, validation of contact).

Diagnostic only: it asserts nothing and required CI never runs it. Each record is one JSON line on stdout. Run
from the repository root with one BLAS thread:

    OPENBLAS_NUM_THREADS=1 python studies/explicit_contact3d_unmet.py k1        # K1 at n = 160 (about 7 minutes)
    OPENBLAS_NUM_THREADS=1 python studies/explicit_contact3d_unmet.py k2        # K2, h_min = a/12 (about 17 minutes)
    OPENBLAS_NUM_THREADS=1 python studies/explicit_contact3d_unmet.py static    # K2-a: static mortar check (about 15 minutes)
    OPENBLAS_NUM_THREADS=1 python studies/explicit_contact3d_unmet.py block     # K2-a: the 2L block, explicit (about 3 minutes)

static: the same sphere and graded quarter block, solved quasi-statically with linear elasticity by
galerkin.contact3d (mortar, active set) against the sphere triangulated as a height field with 0.1 mm spacing:
the explicit part (dynamics, nodal penalty, Neo-Hookean law) is then absent. Blocks L = 20 a at 12, 16, 24 cells
and 2L = 40 a at 18, 24, 36 cells, which keep the grading power, so that the nodes near the contact barely move.
block: the explicit K2 run at h_min = a/3 on the 2L block with 18 cells, against the L block with 12.
"""
import json
import sys

import numpy as np

sys.path.insert(0, "tests/galerkin")

import explicit_contact_cases as cases  # noqa: E402

from galerkin import contact3d  # noqa: E402

P = cases.HERTZ
A_MAX = np.sqrt(P["R"]*P["delta"])
LEVELS = {0: (12, 18), 1: (16, 24), 2: (24, 36)}       # cells for L and for 2L


def _sphere(extent=4*A_MAX, spacing=1e-4):
    """The sphere near its pole as a height field, wound so that the normals point down, toward the block."""
    m = int(np.ceil(extent/spacing))
    g = np.linspace(0.0, m*spacing, m + 1)
    X, Y = np.meshgrid(g, g, indexing="ij")
    Z = P["R"] - np.sqrt(P["R"]**2 - X**2 - Y**2)
    nodes = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    idx = np.arange((m + 1)**2).reshape(m + 1, m + 1)
    a, b, c, d = idx[:-1, :-1].ravel(), idx[1:, :-1].ravel(), idx[1:, 1:].ravel(), idx[:-1, 1:].ravel()
    return nodes, np.concatenate([np.column_stack([a, c, b]), np.column_stack([a, d, c])])


def static(level, L, cells, fraction):
    target = A_MAX/(3, 6, 12)[level]
    mesh = cases.graded_quarter_block(cells, np.log(L/target)/np.log(cells), L=L)
    fixed = {(int(k), 0): 0.0 for k in np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))}
    fixed.update({(int(k), 1): 0.0 for k in np.flatnonzero(np.isclose(mesh.nodes[:, 1], 0.0))})
    fixed.update({(int(k), c): 0.0 for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], -L)) for c in range(3)})
    delta = fraction*P["delta"]
    nodes, triangles = _sphere()
    body = contact3d.ElasticBody3D(mesh, youngs_modulus=P["E"], poisson_ratio=P["nu"], prescribed_displacement=fixed)
    rigid = contact3d.RigidSurface3D(nodes, triangles, prescribed_displacement=[0.0, 0.0, -delta])
    r = contact3d.solve_frictionless_contact_3d([body], [contact3d.ContactPair3D((0, "z1"), rigid)])
    hertz = 4/3*P["E"]/(1 - P["nu"]**2)*np.sqrt(P["R"])*delta**1.5
    return dict(case="static", level=level, L=L, cells=cells, delta_over_registered=fraction,
                force_rel=4*abs(float(r.contact[0].contact_force[2]))/hertz - 1, iterations=r.iterations)


def main(which):
    if which == "k1":
        yield dict(case="k1", **cases.bar_rebound(160))
    elif which == "k2":
        yield dict(case="k2", **cases.hertz_indentation(2))
    elif which == "static":
        for level, (cells, cells_2l) in LEVELS.items():
            for L, n in ((P["L"], cells), (2*P["L"], cells_2l)):
                for fraction in (0.5, 1.0):
                    yield static(level, L, n, fraction)
    elif which == "block":
        for L, n in ((P["L"], 12), (2*P["L"], 18)):
            yield dict(case="block", L=L, **cases.hertz_indentation(0, L=L, cells=n))
    else:
        raise SystemExit("usage: explicit_contact3d_unmet.py k1 | k2 | static | block")


if __name__ == "__main__":
    for record in main(sys.argv[1] if len(sys.argv) > 1 else ""):
        print(json.dumps(record, default=float), flush=True)
