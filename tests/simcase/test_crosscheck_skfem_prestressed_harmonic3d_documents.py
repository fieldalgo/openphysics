# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""PH7 (registered 2026-12-23): ``mechanics.prestressed_harmonic3d`` against scikit-fem on the saved mesh.

The static loads, heat and matrices are those of PM7 (``test_crosscheck_skfem_prestressed_modes3d_documents.py``): two
materials, an uneven temperature, a traction, a pressure and a body force on static supports of their own. The harmonic
loads are another oblique traction, another pressure and another body force, with mass and stiffness damping. scikit-fem
12.0.2 (BSD-3-Clause, a test-only tool) assembles and solves [K + K_sigma - w^2 M - i w (a M + b K)] u = f itself. Gate,
fixed before the first run: 1e-8 of the largest value, for the displacement and for the reactions at the held base.
"""
import numpy as np
import pytest
from scipy.sparse.linalg import splu

import test_mechanics_prestressed_modes3d as P
from crosscheck import require_tool
from test_crosscheck_skfem_prestressed_modes3d_documents import matrices, numbering, places
from test_mechanics_prestressed_harmonic3d import shaken

ALPHA, BETA, HERTZ = 300.0, 2e-7, (0.0, 2e3, 9e3)
HARMONIC = {"traction": {"z1": ["3 MPa", "1 MPa", "-2 MPa"]}, "gauge_pressure": {"top": "4 MPa"},
            "body_force_density": ["5e6 N/m^3", "0 N/m^3", "-3e6 N/m^3"]}


@pytest.mark.parametrize("order", [1, 2])
def test_ph7_every_load_and_both_dampings_against_scikit_fem(order):
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot

    result = P.solved(shaken(P.two_materials(order), HERTZ, HARMONIC, mass_proportional_damping_coefficient=f"{ALPHA} 1/s",
                             stiffness_proportional_damping_coefficient=f"{BETA} s"))
    nodes, tets = np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets)
    basis, side, _fields, k, kg, m, static = matrices(nodes, tets, order)
    load = sk.LinearForm(lambda v, w: 5e6 * v[0] - 3e6 * v[2]).assemble(basis)
    for name, t in (("end", (3e6, 1e6, -2e6)), ("top", (0.0, -4e6, 0.0))):             # a pressure pushes inwards
        face = sk.FacetBasis(basis.mesh, basis.elem, facets=side[name], intorder=4)
        load = load + sk.LinearForm(lambda v, w, t=t: dot(np.array(t)[:, None, None], v)).assemble(face)
    base = basis.get_dofs(side["base"]).all()
    free = np.setdiff1d(np.arange(basis.N), base)
    where, component = places(basis)
    index = numbering(result, where)
    for j, omega in enumerate(2 * np.pi * np.array(HERTZ)):
        whole = (k + kg - omega ** 2 * m - 1j * omega * (ALPHA * m + BETA * k)).tocsr()
        want = np.zeros(basis.N, dtype=complex)
        matrix = whole[free][:, free].tocsc()
        factor = splu(matrix)
        want[free] = factor.solve(load[free].astype(complex))
        want[free] += factor.solve(load[free] - matrix @ want[free])
        held = np.zeros(basis.N, dtype=complex)
        held[base] = (whole @ want - load)[base]
        plain = splu((whole - kg)[free][:, free].tocsc()).solve(load[free].astype(complex))
        assert np.abs(plain - want[free]).max() > 1e-3 * np.abs(want).max()            # the static loads matter
        for name, reference in (("displacement", want), ("reaction_force", held)):
            got = np.asarray(getattr(result, name))[j][index, component]
            error = np.abs(got - reference).max() / np.abs(reference).max()
            print(f"PH7 order {order}, {HERTZ[j]:g} Hz, {name}: {error:.2e}")
            assert error <= 1e-8
    moved = np.asarray(result.static_displacement)[index, component]
    assert np.abs(moved - static).max() <= 1e-8 * np.abs(static).max()
