# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow: the implicit steady solve, solve_compressible_flow_2d_steady (gates IS1-IS10 of the
implicit steady registration, 2026-12-23; docs/packages/galerkin/compressible_flow.md)."""
import numpy as np
import pytest

import compressible_cases as cc
import galerkin.compressible_flow as cf
from galerkin.mesh import rectangle_mesh

C = float(np.sqrt(1.4))


def _channel(**changes):
    mesh = rectangle_mesh(1.0, 0.1, 20, 2)
    t0 = 1 + 0.2 * 0.09
    inlet = cf.SubsonicInflow(total_pressure=t0 ** 3.5, total_temperature=t0, flow_direction=(1, 0))
    bc = {"left": inlet, "right": cf.SubsonicOutflow(pressure=1.0), "top": cf.SlipWall(), "bottom": cf.SlipWall()}
    options = dict(gas=cc.UNIT_GAS, initial_mass_density=1.0, initial_velocity=(0.2 * C, 0.0),
                   initial_pressure=lambda x: 1.0 + 0.05 * np.sin(6 * x[:, 0]), boundary_conditions=bc)
    options.update(changes)
    return mesh, options


def test_is1_the_steady_channel_is_a_fixed_point_of_the_explicit_scheme(record_property):
    mesh, options = _channel()
    steady = cf.solve_compressible_flow_2d_steady(mesh, **options)
    rho, vel, p = steady.density[0], steady.velocity[0], steady.pressure[0]
    march = {k: v for k, v in options.items() if not k.startswith("initial_")}
    dt_steps = 2000
    q = mesh.nodes[mesh.triangles]
    a, b = q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]
    r = float(np.min(np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) / np.linalg.norm(q - np.roll(q, -1, axis=1),
                                                                                       axis=2).sum(axis=1)))
    end = (dt_steps - 0.5) * 0.5 * r / float(np.max(np.linalg.norm(vel, axis=1) + np.sqrt(1.4 * p / rho)))
    explicit = cf.solve_compressible_flow_2d(mesh, initial_mass_density=rho, initial_velocity=vel,
                                             initial_pressure=p, end_time=end, **march)
    change = max(float(np.abs(explicit.density[-1] / rho - 1).max()), float(np.abs(explicit.pressure[-1] / p - 1).max()),
                 float(np.abs(explicit.velocity[-1] - vel).max() / C))
    record_property("newton_steps", steady.step_count)
    record_property("final_residual", float(steady.residual_norms[-1]))
    record_property("explicit_steps", explicit.step_count)
    record_property("explicit_change", change)
    assert change <= 1e-8


def test_is6_a_solve_that_does_not_converge_says_so():
    mesh, options = _channel()
    with pytest.raises(cf.CompressibleSteadyConvergenceError, match="did not reach relative_tolerance") as info:
        cf.solve_compressible_flow_2d_steady(mesh, **options, iteration_limit=3)
    assert len(info.value.history) == 3 and all(not h["rejected"] for h in info.value.history)
    assert info.value.residual < 1.0


def test_is7_the_memory_limit_refuses_before_factoring():
    mesh, options = _channel()
    with pytest.raises(ValueError, match="needs about .* MiB, above memory_limit_bytes"):
        cf.solve_compressible_flow_2d_steady(mesh, **options, memory_limit_bytes=1024)


def test_is9_refusals_before_the_first_step():
    mesh, options = _channel()
    for changes, error, text in (
            (dict(initial_pseudo_courant_number=0.0), ValueError, "> 0"),
            (dict(initial_pseudo_courant_number=10.0, maximum_pseudo_courant_number=1.0), ValueError, "at least"),
            (dict(relative_tolerance=1.0), ValueError, r"\(0, 1\)"),
            (dict(relative_tolerance="1e-10"), TypeError, ""),
            (dict(iteration_limit=2.5), TypeError, "positive integer"),
            (dict(iteration_limit=True), TypeError, "positive integer"),
            (dict(iteration_limit=0), ValueError, "positive integer"),
            (dict(direct_unknown_limit=-1), ValueError, "positive integer"),
            (dict(memory_limit_bytes="1 GB"), TypeError, "positive integer")):
        with pytest.raises(error, match=text):
            cf.solve_compressible_flow_2d_steady(mesh, **{**options, **changes})
