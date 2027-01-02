# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.core.kept_factor in the 3D conjugate heat solve: a factor is used again only for the same matrix, and every answer has the
bits of a solve that keeps nothing."""
import numpy as np
import pytest

from galerkin import conjugate_heat3d
from galerkin.conjugate_heat3d import solve_conjugate_heat_3d
from galerkin.core.kept_factor import KeptFactors, kept_factor, keeping_factors
from galerkin.mesh3d import Mesh3D, box_mesh


def duct(stretch=1.0):
    """A plate under a channel."""
    box = box_mesh(1.0, 1.0, stretch, 4, 3, 4)
    above = box.nodes[box.tets, 2].mean(axis=1) > stretch/2
    return Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=above.astype(int), region_names=["plate", "gas"])


def wind(speed):
    """Along x, still in the plate and on its face."""
    return lambda p: np.stack([speed*np.maximum(p[:, 2] - 0.5, 0.0), 0.0*p[:, 0], 0.0*p[:, 0]], axis=1)


def given(**changes):
    return {**dict(thermal_conductivity={"plate": 2.0, "gas": 0.5}, volumetric_heat_capacity={"plate": 0.0, "gas": 3.0},
                   prescribed_velocity=wind(1.0), prescribed_temperature={"x0": 300.0},
                   heat_source_density={"plate": 5.0, "gas": 0.0}, convection={"z0": (4.0, 290.0)}, inward_heat_flux={"y0": 1.0}), **changes}


@pytest.fixture
def made(monkeypatch):
    """The matrices that were factored."""
    found, real = [], conjugate_heat3d.splu
    monkeypatch.setattr(conjugate_heat3d, "splu", lambda matrix, **options: found.append(matrix) or real(matrix, **options))
    return found


def bits(result):
    return [None if a is None else np.asarray(a).tobytes() for a in (result.temperature, result.heat_flux, result.residual_heat_rate, result.reaction_heat_rate)]


#: a change, and whether the matrix holds it
CHANGES = {
    "nothing": ({}, False),
    "the source": (dict(heat_source_density={"plate": 7.0, "gas": 0.0}), False),
    "a prescribed temperature": (dict(prescribed_temperature={"x0": 310.0}), False),
    "the ambient temperature": (dict(convection={"z0": (4.0, 280.0)}), False),
    "the inward flux": (dict(inward_heat_flux={"y0": 2.0}), False),
    "the plate's conductivity": (dict(thermal_conductivity={"plate": 2.0 + 1e-15, "gas": 0.5}), True),
    "the gas's conductivity": (dict(thermal_conductivity={"plate": 2.0, "gas": 0.6}), True),
    "the heat capacity": (dict(volumetric_heat_capacity={"plate": 0.0, "gas": 3.1}), True),
    "the velocity": (dict(prescribed_velocity=wind(1.1)), True),
    "the heat transfer coefficient": (dict(convection={"z0": (4.1, 290.0)}), True),
    "the face that convects": (dict(convection={"y1": (4.0, 290.0)}), True),
    "another face held": (dict(prescribed_temperature={"x0": 300.0, "z1": 300.0}), True),
    "the order": (dict(element_order=2), True),
    "the stabilization": (dict(stabilization="none"), True),
    "the mesh": (dict(mesh=1.25), True),
}


@pytest.mark.parametrize("change", CHANGES)
def test_a_factor_is_made_again_exactly_when_the_matrix_changed(change, made):
    options, again = CHANGES[change]
    after = given(**{k: v for k, v in options.items() if k != "mesh"})
    first, second = duct(), duct(options.get("mesh", 1.0))
    alone = bits(solve_conjugate_heat_3d(second, **after))
    made.clear()
    with keeping_factors(KeptFactors()) as kept:
        solve_conjugate_heat_3d(first, **given())
        assert bits(solve_conjugate_heat_3d(second, **after)) == alone
        assert len(made) == 1 + again and len(kept.held) == 1
        assert bits(solve_conjugate_heat_3d(second, **after)) == alone and len(made) == 1 + again


def test_nothing_is_kept_outside_above_the_limit_or_after_a_failure(made):
    mesh = duct()
    for kept in (None, KeptFactors(limit=1000)):
        made.clear()
        for _ in range(2):
            if kept is None:
                solve_conjugate_heat_3d(mesh, **given())
            else:
                with keeping_factors(kept):
                    solve_conjugate_heat_3d(mesh, **given())
        assert len(made) == 2 and not (kept and kept.held)
    with keeping_factors(KeptFactors()) as kept:
        solve_conjugate_heat_3d(mesh, **given())
        held, calls = dict(kept.held), []

        def failing():
            calls.append(len(kept.held))                       # the one before is let go first
            raise RuntimeError("singular")
        with pytest.raises(RuntimeError, match="singular"):
            kept_factor("conjugate heat", made[-1]*2.0, np.zeros((made[-1].shape[0], 3)), failing)
        assert held and calls == [0] and not kept.held


def test_the_places_of_the_unknowns_are_read(made):
    """They order the elimination of a large matrix."""
    solve_conjugate_heat_3d(duct(), **given())
    matrix, points, calls = made[-1], np.zeros((made[-1].shape[0], 3)), []

    class Factor:
        nnz = 1
    with keeping_factors(KeptFactors()):
        for places in (points, points.copy(), points + 1e-300):
            kept_factor("a", matrix, places, lambda: calls.append(0) or Factor())
    assert len(calls) == 2
