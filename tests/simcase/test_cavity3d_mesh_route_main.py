# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.cavity3d`` on the mesh route against analytic modes, under refinement (main only).

Pre-registered checks (fixed before measuring, 2026-12-04), through ``simcase.run`` on the unit cube meshed
by ``mesh.element_size`` at h = 0.24, 0.12 and 0.06 m (meshloom; every face a plane of the mesh, so there is
no geometric error floor):

- QE3: empty, every wall PEC, 5 modes at the target f(pi^2), against
  ``refsol.cavity.rectangular_cavity_modes``. Metric: the relative k^2 error of the first group (the three
  modes at 2 pi^2), the maximum over the three. Gates: decreasing; least-squares order >= 1.5; finest < 1e-2.
- QE4: an eps_r = 4 slab over z in [0, 0.5], 6 modes at f(pi^2 / 2), against
  ``refsol.material_cavity.slab_loaded_cavity_modes``. Metric: the computed modes in ascending order matched
  to the first four roots, the maximum relative error. Gates: decreasing; order >= 1.5; finest < 2e-2.
- QE-M: empty with a magnetic wall on x0 (``magnetic_walls``), 4 modes at f(pi^2 / 2). Reference: a magnetic
  wall at x = 0 mirrors the cube into [-1, 1] x [0, 1]^2, whose PEC modes with an odd x index are the
  cube's: the first group 1.25 pi^2 (indices (1, 0, 1) and (1, 1, 0) of the (2, 1, 1) box), then 2.25 pi^2
  twice; four modes close both. Metric: the first group's maximum relative error. Gates: decreasing;
  order >= 1.5; finest < 1e-2.

Each metric uses a whole group with a mode count that closes the groups, so a degenerate group split
differently on each mesh cannot pair different modes. The order of each member of the group is recorded
(printed), not gated. Defined only with ``OPENPHYSICS_GEOMETRY3D_FULL=1`` (the main-only job
``geometry3d-full-cavity``); self-contained, because the job runs it from a copy outside the checkout.

One check runs everywhere, so the file always reports a result (the installed-test runner requires one per
file); it needs neither the switch nor meshloom's compiled kernel. It meshes nothing and checks the references the gates use: QE3's first group is 2 pi^2 three
times, QE-M's mirror gives 1.25 pi^2 twice then 2.25 pi^2 twice, and each of QE4's first four slab-loaded
roots lies between the empty cube's value of that index divided by EPS_SLAB and that value (min-max: eps is
between 1 and EPS_SLAB everywhere).
"""

import math
import os

import numpy as np
import pytest

from refsol.cavity import rectangular_cavity_modes
from refsol.material_cavity import slab_loaded_cavity_modes
from simcase import Document, run

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
SIZES = (0.24, 0.12, 0.06)
C0 = 299_792_458.0
EPS_SLAB = 4.0


def frequency(k_squared):
    return C0 * math.sqrt(k_squared) / (2 * math.pi)


def cavity(h, features=(), magnetic=None, materials=None, count=5, target=None):
    comp = {"dimension": "3d", "length_unit": "m",
            "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
            "background": {"material": "physmat:vacuum"}, "features": list(features)}
    entry = {"type": "em.cavity3d", "search": "near_target", "mode_count": count, "boundary": "pec",
             "target_frequency": f"{target!r} Hz"}
    if magnetic:
        entry["magnetic_walls"] = magnetic
    return {"openphysics": "0.3", "name": "unit cube", "geometry": {"version": 1, "components": {"cavity": comp}},
            "materials": materials or {}, "physics": {"em1": entry}, "mesh": {"element_size": f"{h} m"}}


SLAB = [{"name": "slab", "type": "box", "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5,
         "material": "dielectric"}]
CASES = {
    "QE3": dict(count=5, target=frequency(math.pi ** 2)),
    "QE4": dict(features=SLAB, materials={"dielectric": {"relative_permittivity": EPS_SLAB}}, count=6,
                target=frequency(0.5 * math.pi ** 2)),
    "QE-M": dict(magnetic=["x0"], count=4, target=frequency(0.5 * math.pi ** 2)),
}


def reference(case):
    if case == "QE3":
        modes = rectangular_cavity_modes(box_size=(1.0, 1.0, 1.0), frequency_limit=frequency(4 * math.pi ** 2))
        return np.array(sorted(m.wavenumber_squared for m in modes)), 3
    if case == "QE4":
        modes = slab_loaded_cavity_modes(box_size=(1.0, 1.0, 1.0), thickness=0.5, frequency_limit=frequency(3 * math.pi ** 2),
                                         relative_permittivity=(EPS_SLAB, 1.0))
        return np.array(sorted(float(np.real(m.wavenumber_squared)) for m in modes)), 4
    modes = rectangular_cavity_modes(box_size=(2.0, 1.0, 1.0), frequency_limit=frequency(3 * math.pi ** 2))
    odd = sorted(m.wavenumber_squared for m in modes if m.indices[0] % 2 == 1)
    return np.array(odd), 2


def study(case):
    ref, group = reference(case)
    rows, errors, members = [], [], []
    for h in SIZES:
        result = run(Document.from_dict(cavity(h, **CASES[case])), verbose=False)
        k2 = np.sort(np.real(np.asarray(result.wavenumber_squared)))
        each = np.abs(k2[:group] - ref[:group]) / ref[:group]
        errors.append(float(each.max()))
        members.append(each)
        rows.append({"h": h, "free_edges": result.summary()["free_edges"], "error": errors[-1],
                     "k2_over_pi2": [round(float(v) / math.pi ** 2, 8) for v in k2]})
    logs = np.log(np.array(SIZES))
    order = float(np.polyfit(logs, np.log(errors), 1)[0])
    member_orders = [round(float(np.polyfit(logs, np.log([m[i] for m in members]), 1)[0]), 4) for i in range(group)]
    print(f"{case} reference k2/pi2 {[round(float(v) / math.pi ** 2, 6) for v in ref[:group + 2]]}")
    for row in rows:
        print(f"{case} {row}")
    print(f"{case} order {order:.4f}; each member's order (recorded, not gated) {member_orders}")
    return errors, order


def test_the_references_are_the_analytic_groups():
    ref, group = reference("QE3")
    assert group == 3 and np.allclose(ref[:3], 2 * math.pi ** 2) and ref[2] < ref[3]
    ref, group = reference("QE-M")
    assert group == 2 and np.allclose(ref[:4], [1.25 * math.pi ** 2] * 2 + [2.25 * math.pi ** 2] * 2)
    ref, group = reference("QE4")
    empty = np.array(sorted(m.wavenumber_squared for m in rectangular_cavity_modes(
        box_size=(1.0, 1.0, 1.0), frequency_limit=frequency(3 * math.pi ** 2))))
    assert group == 4 and len(ref) >= 4 and np.all(np.diff(ref) >= 0)
    assert np.all(ref[:4] >= empty[:4] / EPS_SLAB * (1 - 1e-12)) and np.all(ref[:4] <= empty[:4] * (1 + 1e-12)), (
        ref[:4] / math.pi ** 2, empty[:4] / math.pi ** 2)


if FULL:
    @pytest.mark.parametrize("case, finest", [("QE3", 1e-2), ("QE4", 2e-2), ("QE-M", 1e-2)])
    def test_the_mesh_route_converges_to_the_analytic_modes(case, finest):
        meshloom = pytest.importorskip("meshloom")
        if not meshloom.kernel_available():
            pytest.skip("meshloom's compiled kernel is not built in this environment")
        if case == "QE3":
            ref, _ = reference(case)
            assert np.allclose(ref[:3], 2 * math.pi ** 2) and ref[2] < ref[3]
        if case == "QE-M":
            ref, _ = reference(case)
            assert np.allclose(ref[:4], [1.25 * math.pi ** 2] * 2 + [2.25 * math.pi ** 2] * 2)
        errors, order = study(case)
        assert errors[0] > errors[1] > errors[2], errors
        assert order >= 1.5, (order, errors)
        assert errors[-1] < finest, errors
