# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Curved (isoparametric) P2 heat and elasticity against stored scikit-fem values of the same discretization.

Registered before the results, and the stored values were produced before any galerkin value of these cases.
The records are scikit-fem 12.0.2 MeshTri2 isoparametric P2 solves on the registered meshes (counter-clockwise
triangles), curved map, 36-point Duffy volume rule and 6-point Gauss-Legendre rule along the quadratic edges,
for n = 2, 4, 8, 16, curved and straight-sided:

- X-H (``curved_p2_heat_xh_annulus.json``): steady heat on the annulus 1..3, k = 2 W/(m K), inward flux
  1000 W/m^2 on the inner circle, convection (50 W/(m^2 K), 300 K) on the outer, no prescribed temperature;
- X-E (``curved_p2_elasticity_xe_lame.json``): plane strain Lame cylinder on the quarter annulus 1..2,
  E = 200 GPa, nu = 0.3, inner pressure 100 MPa as -p n, u_y = 0 on the bottom side, u_x = 0 on the left.

Gates: X-0 the meshes are the same (node and triangle counts, SHA-256 of the int64 triangle array, and the
coordinate sums within 1e-12 of the summed magnitudes, asserted first); X-1 vertex values within 1e-10 of their largest magnitude;
X-2 the energy U^T (K + R) U (heat; R the convection matrix) or U^T K U (elasticity), the outer convection
heat int h (T - 300) ds and the mean inner radial displacement int u.(x/|x|) ds / int ds, each within 1e-10
relative. The functionals are recomputed here from the P2 field with the same rules.
"""
import hashlib

import numpy as np
import pytest

from reference_loader import load_reference
from galerkin import _elasticity_p2, _heat_p2
from galerkin import _p2_boundary, _p2_geometry as p2
from galerkin.core.quadrature import triangle_product_rule
from galerkin.elasticity import solve_elasticity
from galerkin.thermal import solve_steady_heat
from curved_p2_cases import Captured, annulus, circles, geometry, quarter
from pathlib import Path

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
#: each record loaded by a literal file name (the record audit looks for it)
RECORDS = {
    "X-H": lambda: load_reference(HERE / "curved_p2_heat_xh_annulus.json"),
    "X-E": lambda: load_reference(HERE / "curved_p2_elasticity_xe_lame.json"),
}
LEVELS = (2, 4, 8, 16)
K, FLUX, H, AMBIENT = 2.0, 1000.0, 50.0, 300.0
E, NU, P = 200e9, 0.3, 1e8


def _mesh(case, n):
    if case == "X-H":
        return annulus(1, 3, n), circles(inner=1, outer=3)
    return quarter(1, 2, n), circles(inner=1, outer=2)


def _edge(mesh, sp, tag):
    """(dofs (E, 3), points (E, Q, 2), weights (E, Q), shapes (3, Q)) of the 6-point rule on a tag's edges."""
    rules, shape = _p2_boundary.edge_rule(mesh, sp, _p2_boundary.dof_points(mesh, sp), [(tag, None)], "check", False)
    _, _, dofs, points, _, weights = rules[0]
    return dofs, points, weights, shape


def _heat(mesh, edges):
    with Captured(_heat_p2) as seen:
        result = solve_steady_heat(mesh, thermal_conductivity=K, prescribed_temperature={},
                                   inward_heat_flux={"inner": FLUX}, convection={"outer": (H, AMBIENT)},
                                   element_order=2, curved_edges=edges)
    T = seen.last["full_temperature"]
    sp, X = geometry(mesh, edges)
    bary, weights = triangle_product_rule()
    _, grad, det = p2.iso_geometry(X, bary)
    g = np.einsum("tqid,ti->tqd", grad, T[sp.cells])
    volume = np.sum(weights[None, :]*det/2*K*np.sum(g**2, axis=2))
    dofs, _, w, shape = _edge(mesh, sp, "outer")
    t_edge = np.einsum("kq,ek->eq", shape, T[dofs])
    energy = volume + np.sum(w*H*t_edge**2)
    robin = np.sum(w*H*(t_edge - AMBIENT))
    return result.temperature, {"energy": energy, "outer_robin_heat": robin}


def _lame(mesh, edges):
    with Captured(_elasticity_p2) as seen:
        result = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", element_order=2,
                                  curved_edges=edges, prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0},
                                  traction={"inner": lambda pts, nrm: -P*nrm})
    U = seen.last["full_displacement"]
    sp, X = geometry(mesh, edges)
    bary, weights = triangle_product_rule()
    _, grad, det = p2.iso_geometry(X, bary)
    strain = np.einsum("tqai,ti->tqa", _elasticity_p2._strain_matrix(grad),
                       U[sp.cells].reshape(len(sp.cells), 12))
    mu = E/(2*(1 + NU))
    lam = E*NU/((1 + NU)*(1 - 2*NU))
    D = np.array([[lam + 2*mu, lam, 0], [lam, lam + 2*mu, 0], [0, 0, mu]])
    energy = np.sum(weights[None, :]*det/2*np.einsum("tqa,ab,tqb->tq", strain, D, strain))
    dofs, points, w, shape = _edge(mesh, sp, "inner")
    u_edge = np.einsum("kq,ekd->eqd", shape, U[dofs])
    radial = points/np.linalg.norm(points, axis=2)[..., None]
    mean = np.sum(w*np.sum(u_edge*radial, axis=2))/np.sum(w)
    return result.displacement, {"energy": energy, "mean_inner_radial_displacement": mean}


@pytest.mark.parametrize("case", sorted(RECORDS))
def test_stored_skfem_curved_p2_heat_and_elasticity(case, record_property):
    ref = RECORDS[case]()
    assert ref.record["comparison"] == "same-discretization"
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_heat_elasticity_p2_curved.py"]
    assert list(ref.inputs["levels_n"]) == list(LEVELS)
    hashes = ref.inputs["mesh_hashes"]
    vertex = "vertex_temperature" if case == "X-H" else "vertex_displacement"
    functionals = ("energy", "outer_robin_heat") if case == "X-H" else ("energy", "mean_inner_radial_displacement")
    measured = {}
    for kind in ("curved", "straight"):
        for k, n in enumerate(LEVELS):
            mesh, circle = _mesh(case, n)
            # X-0, first: the same mesh.
            tris = np.ascontiguousarray(np.asarray(mesh.triangles, dtype="<i8"))
            assert hashlib.sha256(tris.tobytes()).hexdigest() == hashes[kind][f"n{n:02d}"]["triangles_int64_sha256"]
            assert int(ref.arrays[f"node_count_{kind}"][k]) == len(mesh.nodes)
            assert int(ref.arrays[f"triangle_count_{kind}"][k]) == len(mesh.triangles)
            x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
            # relative to the sum of magnitudes: sum_x and sum_y are near 0 on the symmetric annulus
            for name, value, size in (("sum_x", x.sum(), np.abs(x).sum()), ("sum_y", y.sum(), np.abs(y).sum()),
                                      ("sum_r2", (x**2 + y**2).sum(), (x**2 + y**2).sum())):
                stored = float(ref.arrays[f"{name}_{kind}"][k])
                assert abs(value - stored) <= 1e-12*size, (kind, n, name, value, stored)
            values, got = (_heat if case == "X-H" else _lame)(mesh, circle if kind == "curved" else None)
            stored_v = np.asarray(ref.arrays[f"{vertex}_{kind}_n{n:02d}"])
            assert stored_v.shape == values.shape
            x1 = float(np.abs(values - stored_v).max()/np.abs(stored_v).max())
            x2 = {f: abs(got[f] - float(ref.arrays[f"{f}_{kind}"][k]))/abs(float(ref.arrays[f"{f}_{kind}"][k]))
                  for f in functionals}
            measured[f"{kind}_n{n:02d}"] = dict(vertex=x1, **x2)
            assert x1 <= 1e-10, (kind, n, x1)                                    # X-1
            for f, d in x2.items():
                assert d <= 1e-10, (kind, n, f, d)                               # X-2
    record_property("skfem_curved_p2_differences", measured)
