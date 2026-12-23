# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Charges of open-boundary electrostatic solves with permittivity ratios up to 1e6.

Registered before the implementation: no refusal; the conductor's charge is the one at infinity to 1e-10; the checks
refuse a wrong solve. A dense shell tends to a floating conductor and the capacitance to its limit as 1/ratio, so the
steps between ratios of 1e4, 1e5 and 1e6 must fall by ten: that needs charges good to about 1e-10.
"""
import numpy as np
import pytest

pytest.importorskip("meshloom")
from open3d_meshes import shell_mesh  # noqa: E402

from galerkin import electrostatics3d_open as eo  # noqa: E402

PLACES = ("on the sphere", "floating", "floating cap")


def problem(place, ratio, loss=1.0):
    mesh, _ = shell_mesh([0.5, 0.7, 0.95, 1.3], 4, ["in", "mid", "out"])
    region = np.array(list(mesh.region_names))[mesh.regions]
    dense = region == ("in" if place == "on the sphere" else "mid")
    if place == "floating cap":
        dense &= mesh.nodes[mesh.tets].mean(axis=1)[:, 2] > 0
    return mesh, np.where(dense, ratio, 1.0)*loss, np.unique(mesh.tagged_faces["inner"])


@pytest.mark.parametrize("loss", [1.0, 1 + 0.02j])
@pytest.mark.parametrize("place", PLACES)
def test_the_capacitance_tends_to_the_floating_conductor_as_the_inverse_ratio(place, loss):
    C = []
    for ratio in (1e4, 1e5, 1e6):
        mesh, eps, sphere = problem(place, ratio, loss)
        C.append(eo.capacitance_matrix_3d_open(mesh, relative_permittivity=eps, conductors={"s": sphere},
                                               open_boundary="outer")[0, 0])
        solved = eo.solve_electrostatics_3d_open(mesh, relative_permittivity=eps, conductors={"s": (sphere, 1.0)},
                                                 open_boundary="outer")
        assert abs(solved.charge["s"] - C[-1]) <= 1e-10*abs(C[-1])
        assert abs(solved.charge["s"] + solved.charge["infinity"]) <= 1e-10*abs(C[-1])
        assert abs(2*solved.stored_energy - C[-1]) <= 1e-10*abs(C[-1])
    assert abs((C[1] - C[0])/(C[2] - C[1]) - 10) <= 0.02


FAULTS = ("one wrong node", "held nodes missing", "load dropped", "factor off", "factor of another permittivity")


@pytest.mark.parametrize("fault", FAULTS)
@pytest.mark.parametrize("place", PLACES)
def test_the_checks_refuse_a_wrong_solve(place, fault, monkeypatch):
    mesh, eps, sphere = problem(place, 1e6)
    changed = eps*np.random.default_rng(1).uniform(1, 1.02, mesh.num_tets)
    changed[eps == 1] = 1                                      # the exterior must stay homogeneous
    other = eo._setup(mesh, np.where(eps > 1, changed, 1.0), "outer", None, {"s": sphere}, None)["K"]
    plain, kept = eo._symmetric_solve, {}

    def faulty(K, load, fixed, values, cache):
        """The fault is in the first solve and in its correction alike."""
        free = np.setdiff1d(np.arange(K.shape[0]), fixed)
        if fault == "held nodes missing":
            fixed, values = fixed[:-3], values[:-3]
        if fault == "load dropped":
            load = 0*load
        if fault == "factor of another permittivity":
            K, cache = 1.01*other, kept
        v = plain(K, load, fixed, values, cache)
        if fault == "one wrong node":
            v[free[len(free)//2]] += 1e-3
        if fault == "factor off":
            v[free] *= 1.001
        return v
    solve = {"relative_permittivity": eps, "conductors": {"s": (sphere, 1.0)}, "open_boundary": "outer",
             "free_charge_density": 1e-9 if fault == "load dropped" else None}
    eo.solve_electrostatics_3d_open(mesh, **solve)
    monkeypatch.setattr(eo, "_symmetric_solve", faulty)
    with pytest.raises(ValueError, match="electrostatic solve"):
        eo.solve_electrostatics_3d_open(mesh, **solve)


@pytest.mark.parametrize("fault", ["reactions", "stiffness"])
def test_the_energy_route_sees_what_every_balance_keeps(fault, monkeypatch):
    mesh, eps, sphere = problem("floating", 50.0)
    problem_ = {"relative_permittivity": eps, "conductors": {"s": sphere}, "open_boundary": "outer"}
    if fault == "stiffness":
        setup = eo._setup

        def scaled(*args):
            shared = setup(*args)
            return {**shared, **{name: 1.001*shared[name] for name in ("K", "volume")}, "robin": 1.001*shared["robin"]}
        monkeypatch.setattr(eo, "_setup", scaled)
    else:
        flux = eo.flux

        def wrong(K, differences):
            out = flux(K, differences)
            out[sphere] *= 1.001
            return out
        monkeypatch.setattr(eo, "flux", wrong)
    with pytest.raises(ValueError, match="electrostatic solve failed the charge (balance|check)"):
        eo.solve_electrostatics_3d_open(mesh, **{**problem_, "conductors": {"s": (sphere, 1.0)}})
    monkeypatch.setattr(eo.common, "check_charges", lambda *args: None)
    with pytest.raises(ValueError, match="electrostatic solve failed the charge balance|routes disagree"):
        eo.capacitance_matrix_3d_open(mesh, **problem_)
