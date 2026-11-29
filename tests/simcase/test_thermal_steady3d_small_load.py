# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.steady3d`` with a small source and only a fixed temperature: the reproducer.

The document below (a 10 x 10 x 1 mm plate, k = 1 W/(m K), Q = 1 W/m^3, 300 K on z0, the
rest insulated, the meshine.extrude route) was refused with "heat solve failed the normalized
heat balance tolerance": the solver worked in absolute temperature and the rounding of K T at
300 K (about 1e-15 W) exceeded 1e-10 of the 1e-7 W load. It now solves for the increment from
300 K (tests/galerkin/test_thermal3d_reference_shift.py).

Checks:

- the run succeeds at element_size 1, 0.5 and 0.25 mm, with a heat balance <= 1e-14 and the
  reaction on z0 returning the generated heat to a relative 1e-12;
- against the 1D slab T(z) = 300 + q (2 L z - z^2) / (2 k), the maximum nodal error over the
  peak rise q L^2 / (2 k) is <= 0.15, 0.05 and 0.015 at the three sizes, decreasing, with a
  least-squares order >= 1.5. This error is the tetrahedral discretization (one element
  through the thickness at 1 mm), which the fix does not change. These gates were set after
  measuring 0.102, 0.032 and 0.0094 (order 1.7) with the shifted solve, so they are a
  regression guard on the unchanged discretization, not independent evidence of accuracy.
"""

import copy

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402

SIZES_MM = (1.0, 0.5, 0.25)
GATES = (0.15, 0.05, 0.015)
L, Q, K = 1e-3, 1.0, 1.0                       # m, W/m^3, W/(m K)
REPRODUCER = {
    "openphysics": "0.3", "name": "small source",
    "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 1},
        "background": {"material": None},
        "features": [{"name": "s", "type": "layers", "z0": 0,
                      "layers": [{"name": "a", "thickness": 1, "material": "m"}]}]}}},
    "materials": {"m": {"thermal_conductivity": "1 W/(m K)"}},
    "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
                         "heat_source_density": "1 W/m^3"}},
    "mesh": {"element_size": "1 mm"}}


def solve(h_mm):
    data = copy.deepcopy(REPRODUCER)
    data["mesh"]["element_size"] = f"{h_mm} mm"
    return run(Document.from_dict(data), verbose=False)


def test_the_reproducer_runs_balanced_and_converges_to_the_slab():
    errors = []
    for h_mm in SIZES_MM:
        result = solve(h_mm)
        assert result.route == "extrude"
        solution = result.solution
        load = float(solution.generated_heat_rate.sum())
        assert abs(load - Q * 10e-3 * 10e-3 * L) <= 1e-12 * load
        assert solution.relative_conservation_residual <= 1e-14, solution.relative_conservation_residual
        bottom = result.mesh.boundary["z0"]
        assert abs(float(result.reaction_heat_rate[bottom].sum()) + load) <= 1e-12 * load
        z = result.node_coordinates[:, 2]
        exact = 300.0 + Q * (2 * L * z - z * z) / (2 * K)
        errors.append(float(np.max(np.abs(result.temperature - exact))) / (Q * L * L / (2 * K)))
    print("small-load slab: max nodal error / peak rise", [f"{e:.4g}" for e in errors])
    assert all(e <= gate for e, gate in zip(errors, GATES)), errors
    assert errors[0] > errors[1] > errors[2], errors
    order = float(np.polyfit(np.log(SIZES_MM), np.log(errors), 1)[0])
    assert order >= 1.5, (order, errors)
