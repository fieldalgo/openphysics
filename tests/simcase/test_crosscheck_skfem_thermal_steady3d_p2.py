# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) 3D steady heat against scikit-fem ``ElementTetP2`` on the same mesh (Q6).

The meshes are simcase's meshes of the two Studio 3D heat cards (card 1 at 40 um on the meshloom
route, card 2 at 0.1 m on the builder route); the solve is galerkin's private quadratic entry,
``galerkin._thermal3d_p2.solve_steady_heat``, with the inputs ``thermal.steady3d`` hands to the
P1 solver. scikit-fem (BSD-3-Clause, a test-only tool) assembles its own P2 stiffness and load on
the same nodes and tetrahedra, with each tetrahedron's k and Q classified independently of
simcase's region mapping, as the P1 check X1 of ``test_crosscheck_skfem_thermal_steady3d.py`` does.

Pre-registered (2026-11-29, before any run):

- Q6: the two dof sets are matched by coordinates (vertices, then edge midpoints). "Relative" is
  X1's ``crosscheck.relative_difference``: max |a - b| / max |b| over all entries (for
  temperatures, divided by the largest absolute temperature, not by the rise), and for each
  ``prescribed_temperature`` name |a - b| / |b| of its heat rate (reactions summed over the name's
  vertices and its faces' edge dofs). Gate 1e-9 for both.
- Reported, not gated: the same temperature difference divided by the largest rise above the lowest
  fixed temperature. Dividing by the largest absolute temperature makes 1e-9 some 3e-7 to 1e-6 K,
  which is coarse against a rise of millikelvin, so the reader is shown both.

The gate's margin (2026-12-01): the largest gated figure is card 2's heat rate on z0, 7.17e-11
against 1e-9 with the default BLAS core and 7.39e-11 in the worst of eight settings run
(OPENBLAS_CORETYPE Sandybridge), a margin of 13.5. It was 1.73e-12 until the solve was changed to
work on the rise above a reference temperature, as the linear solver does: scikit-fem solves for
the absolute temperature, so the two no longer share the rounding of K T at 300 K, and what is
compared now holds scikit-fem's own rounding of it. The figures are differences between two
codes' roundings, not errors of either against an exact value.
"""
import numpy as np
import pytest

from crosscheck import relative_difference, require_tool

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin import QuadraticMesh3D  # noqa: E402
from galerkin import _thermal3d_p2 as p2  # noqa: E402
from simcase import Document, thermal3d  # noqa: E402

import test_crosscheck_skfem_thermal_steady3d as x1  # noqa: E402

GATE = 1e-9


def skfem_p2_on(sk, nodes, tets, k, q, fixed_at):
    """scikit-fem's own P2 solve on the given mesh. ``fixed_at``: [(value, predicate on (3, n) points)].
    Returns the dof coordinates (n, 3), T and K T - f."""
    from skfem.models.poisson import laplace, unit_load
    mesh = sk.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T), sort_t=False)
    basis = sk.Basis(mesh, sk.ElementTetP2())
    stiffness = sum(value * laplace.assemble(basis.with_elements(np.flatnonzero(k == value)))
                    for value in np.unique(k))
    load = sum(value * unit_load.assemble(basis.with_elements(np.flatnonzero(q == value)))
               for value in np.unique(q) if value != 0) if np.any(q) else np.zeros(basis.N)
    x = np.zeros(basis.N)
    dofs = []
    for value, where in fixed_at:
        mine = basis.get_dofs(where).all()
        x[mine] = value
        dofs.append(mine)
    dofs = np.unique(np.concatenate(dofs))
    x = sk.solve(*sk.condense(stiffness, load, x=x, D=dofs))
    return basis.doflocs.T, x, stiffness @ x - load


def match(ours, theirs):
    """For each of our dof points, the index of scikit-fem's dof at the same place."""
    scale = np.abs(ours).max()
    keys = lambda a: [tuple(row) for row in np.round(a / scale * 1e9).astype(np.int64).tolist()]   # noqa: E731
    index = {key: i for i, key in enumerate(keys(theirs))}
    assert len(index) == len(theirs)
    return np.array([index[key] for key in keys(ours)])


def compare(doc, coefficients, fixed_at):
    sk = require_tool("scikit-fem")
    document = Document.from_dict(doc)
    mesh, _route, built = thermal3d.build(document)
    kwargs, by_key = thermal3d.solver_inputs(document, mesh, built)
    # the kind's fixed nodes are the linear solver's; the quadratic space is told node by node, the
    # mid-edge nodes of each prescribed plane included
    points = QuadraticMesh3D(mesh).nodes
    named = {int(dof): value for _name, value, predicate in fixed_at for dof in np.flatnonzero(predicate(points.T))}
    assert {dof for dof in named if dof < len(mesh.nodes)} == set(kwargs["prescribed_temperature"])
    ours = p2.solve_steady_heat(mesh, **{**kwargs, "prescribed_temperature": named})
    nodes, tets = np.asarray(mesh.nodes), np.asarray(mesh.tets)
    k, q = coefficients(mesh)
    where, temperature, reaction = skfem_p2_on(sk, nodes, tets, k, q, [(v, w) for _n, v, w in fixed_at])
    order = match(ours.space.nodes, where)
    found = {"nodal and mid-edge temperature": relative_difference(ours.full_temperature, temperature[order])}
    lowest = min(value for _name, value, _where in fixed_at)
    rise = np.abs(temperature - lowest).max()
    over_rise = np.abs(ours.full_temperature - temperature[order]).max() / rise
    for (name, _value, predicate) in fixed_at:
        points = ours.space.nodes
        mine = np.flatnonzero(predicate(points.T))
        theirs = reaction[order][mine].sum()
        found[f"reaction heat rate on {name}"] = abs(ours.full_reaction_heat_rate[mine].sum() - theirs) / abs(theirs)
    print(f"{len(tets)} tetrahedra, {ours.space.num_nodes} dofs ({ours.unknowns} unknowns): "
          + ", ".join(f"{name} {value:.2e}" for name, value in found.items())
          + f"; reported: temperature difference over the largest rise ({rise:.6g} K) {over_rise:.2e}")
    for name, value in found.items():
        assert value <= GATE, (name, value)
    assert set(by_key) == {name for name, _v, _w in fixed_at}


def test_q6_card1_same_mesh_against_skfem_p2():
    compare(x1.card(x1.CARD1, "40 um"), x1.card1_mesh_coefficients,
            [("z0", 300.0, lambda p: p[2] == 0.0)])


def test_q6_card2_same_mesh_against_skfem_p2():
    doc = x1.card(x1.CARD2)
    comp = doc["geometry"]["components"]["c"]
    features = {f["name"]: f["material"] for f in comp["features"]}
    conductivity = {m: float(v["thermal_conductivity"].split()[0]) for m, v in doc["materials"].items()}

    def coefficients(mesh):
        material = [features.get(name, comp["background"]["material"]) for name in mesh.region_names]
        k = np.array([conductivity[m] for m in material])[np.asarray(mesh.regions)]
        return k, np.zeros(len(k))
    compare(doc, coefficients, [("z0", 300.0, lambda p: p[2] == 0.0), ("z1", 301.0, lambda p: p[2] == 1.0)])
