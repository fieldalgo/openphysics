# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``solve_steady_electric_3d(preconditioner=...)``: the iteration's answers, when the factorization decides, and what is untouched."""
import numpy as np
import pytest

from galerkin import Mesh3D, _spd_solve, box_mesh, electric3d
from galerkin.electric3d import solve_steady_electric_3d
from test_electric_floating_conductors3d import loose_conductor

NAMES = ("electric_potential", "electric_field", "current_density", "joule_power_density")


def solved(n=23, ratio=1e6, island=False, **more):
    """A cube of ``n`` elements an edge between 6 V and 1 V: a good conductor beside, or inside, a poor one."""
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    good = np.all(np.abs(centre - 0.5) < 1/6, axis=1) if island else centre[:, 2] < 0.5
    return solve_steady_electric_3d(mesh, electrical_conductivity=np.where(good, ratio, 1.0),
                                    prescribed_electric_potential={"x0": 6.0, "x1": 1.0}, **more)


def same_bits(one, other):
    return (all(getattr(one, name).tobytes() == getattr(other, name).tobytes() for name in NAMES)
            and dict(one.inward_current) == dict(other.inward_current))


@pytest.fixture(scope="module")
def direct():
    """The factorization, whatever the default is."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(electric3d, "DEFAULT_PRECONDITIONER", None)
        return solved()


@pytest.mark.parametrize("preconditioner", ["diagonal", "amg"])
def test_the_iteration_gives_the_answer_of_the_factorization(direct, preconditioner):
    if preconditioner == "amg":
        pytest.importorskip("pyamg")
    result = solved(preconditioner=preconditioner)
    assert np.max(np.abs(result.electric_potential - direct.electric_potential)) <= 1e-9 * 5
    for tag, current in direct.inward_current.items():
        assert result.inward_current[tag] == pytest.approx(current, rel=1e-9, abs=0)
    path = result.solver_path
    assert path["preconditioner"] == preconditioner and path["iterations"] > 0 and not path["factorized"]
    assert direct.solver_path == {"preconditioner": None, "iterations": 0, "factorized": True}


def test_a_small_system_and_the_default_keep_their_bits(direct, monkeypatch):
    assert same_bits(solved(n=6, preconditioner="diagonal"), solved(n=6))
    monkeypatch.setattr(electric3d, "DEFAULT_PRECONDITIONER", "diagonal")
    assert same_bits(solved(), solved(preconditioner="diagonal")) and same_bits(solved(n=6), solved(n=6, preconditioner="diagonal"))


def test_the_factorization_decides_when_the_iteration_does_not(direct, monkeypatch):
    """After an iteration that is not accepted, and after an accepted one that the power balance refuses."""
    iterated = electric3d._iterated
    monkeypatch.setattr(electric3d, "_iterated", lambda *a: [v * (1 + 1e-6 * np.sin(np.arange(len(v)))) for v in iterated(*a)])
    result = solved(preconditioner="diagonal")
    assert same_bits(result, direct) and result.solver_path["factorized"] and result.solver_path["iterations"] > 0
    monkeypatch.setattr(electric3d, "_iterated", iterated)
    monkeypatch.setattr(_spd_solve, "iteration_cap", lambda n: 3)
    result = solved(preconditioner="diagonal")
    assert same_bits(result, direct) and result.solver_path["factorized"]


def test_a_conductor_that_no_terminal_touches_is_corrected_with_the_iteration():
    pytest.importorskip("pyamg")
    direct, amg = solved(n=24, ratio=1e8, island=True), solved(n=24, ratio=1e8, island=True, preconditioner="amg")
    assert not amg.solver_path["factorized"]
    for name in ("electric_potential", "current_density"):
        one, other = getattr(amg, name), getattr(direct, name)
        assert np.max(np.abs(one - other)) <= 1e-8 * np.max(np.abs(other))


def test_a_nearly_loose_conductor_is_left_to_the_factorization():
    """Refused until 2026-12-25; now both routes give the limit of an infinitely good conductor."""
    mesh = box_mesh(1.0, 1.0, 1.0, 24, 24, 24)
    potential, current = loose_conductor(mesh, np.all(np.abs(mesh.nodes[mesh.tets].mean(axis=1) - 0.5) < 1/6, axis=1))
    direct, iterated = (solved(n=24, ratio=1e16, island=True, preconditioner=name) for name in (None, "diagonal"))
    for result in (direct, iterated):
        assert result.solver_path["factorized"]
        assert np.max(np.abs(result.electric_potential - potential)) <= 1e-10
        assert result.inward_current["x0"] == pytest.approx(current, rel=1e-10, abs=0)
    assert np.max(np.abs(iterated.current_density - direct.current_density)) <= 1e-9 * np.max(np.abs(direct.current_density))


def test_what_is_refused_stays_refused():
    """A body that touches no terminal and no other body: any potential of it would do."""
    one, count = box_mesh(1.0, 1.0, 1.0, 23, 23, 23), 24**3
    mesh = Mesh3D(np.vstack([one.nodes, one.nodes + [2.0, 0.0, 0.0]]), np.vstack([one.tets, one.tets + count]),
                  tagged_faces={**one.tagged_faces, **{tag + "b": faces + count for tag, faces in one.tagged_faces.items()}})
    for preconditioner in (None, "diagonal"):
        with pytest.raises(ValueError, match="each connected mesh component needs a prescribed electric potential"):
            solve_steady_electric_3d(mesh, electrical_conductivity=1.0, prescribed_electric_potential={"x0": 6.0, "x1": 1.0},
                                     preconditioner=preconditioner)
    for value in ("ilu", 1, True):
        with pytest.raises(ValueError, match="preconditioner must be"):
            solved(n=2, preconditioner=value)
