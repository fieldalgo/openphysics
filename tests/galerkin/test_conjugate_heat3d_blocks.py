# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The element matrices of the 3D conjugate heat solve, made for a few tetrahedra at once: the same bytes, whatever their number, in little memory."""
import tracemalloc

import numpy as np
import pytest

from galerkin import conjugate_heat3d
from galerkin.conjugate_heat3d import solve_conjugate_heat_3d
from galerkin.mesh3d import Mesh3D, box_mesh


def solved(order, stabilization):
    """A heated plate under a gas that moves over it, in 5,760 tetrahedra: two chunks of the assembly."""
    box = box_mesh(1.0, 1.0, 1.0, 12, 8, 10)
    above = box.nodes[box.tets, 2].mean(axis=1) > 0.5
    mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=above.astype(int), region_names=["plate", "gas"])
    return solve_conjugate_heat_3d(
        mesh, element_order=order, stabilization=stabilization, thermal_conductivity={"plate": 2.0, "gas": 0.05},
        volumetric_heat_capacity={"plate": 0.0, "gas": 30.0}, prescribed_temperature={"x0": 300.0}, convection={"z0": (4.0, 290.0)},
        heat_source_density=lambda p: 5.0 + p[:, 0]*p[:, 1],
        prescribed_velocity=lambda p: np.stack([np.maximum(p[:, 2] - 0.5, 0.0)*(1 + p[:, 1]), 0.0*p[:, 0], 0.0*p[:, 0]], axis=1))


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("order, stabilization", [(1, "supg"), (2, "supg"), (2, "none")])
def test_the_answer_does_not_depend_on_the_block(order, stabilization, monkeypatch):
    def answer(block):
        monkeypatch.setattr(conjugate_heat3d, "_BLOCK", block)
        r = solved(order, stabilization)
        return [np.asarray(a).tobytes() for a in (r.temperature, r.heat_flux, r.residual_heat_rate, r.reaction_heat_rate)]
    as_shipped = answer(conjugate_heat3d._BLOCK)
    assert as_shipped == answer(conjugate_heat3d._CHUNK) == answer(1000)


@pytest.mark.filterwarnings("ignore")
def test_the_assembly_takes_little_memory(monkeypatch):
    """A whole chunk at once takes 300 MB and more at the points."""
    class Assembled(Exception):
        pass

    def stop(*_):
        raise Assembled
    monkeypatch.setattr(conjugate_heat3d, "_exterior_mask", stop)               # the first step after the assembly
    tracemalloc.start()
    try:
        with pytest.raises(Assembled):
            solved(2, "supg")
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 120e6
