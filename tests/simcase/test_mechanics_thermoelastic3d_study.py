# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""TS5 (study, recorded only, no gate): thermal bending of a three-layer strip in mechanics.thermoelastic3d.

Pre-registered 2026-11-29. A three-layer strip, nu = 0, at a uniform temperature change, on three meshes,
against ``refsol.bimetal.curvature``. The curvature error and its slope are printed ("TS5 ...") and
recorded in docs/packages/simcase/mechanics_thermoelastic3d.md; nothing is asserted about them. P1
tetrahedra may lock in bending.

The strip lies along x and is stacked along z (layers a, b, c from z = 0); it is a quarter of a strip
of length 2 L and width 2 W: rollers on x0 and y0 are its symmetry planes. A roller on a small patch of
the bottom (``patch.z0``, the feature ``patch`` of the bottom layer's material at the corner) holds the
vertical translation. The temperature is uniform up to galerkin's rounding: z0 at 300 K plus the change,
and every other outer face insulated. With nu = 0 the plate curvature equals the beam curvature, so the
curvature fitted on the top face, u_z = c - kappa_x x^2 / 2 - kappa_y y^2 / 2 over x <= L / 2, is
compared with the layered-beam value.
"""

import json

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from refsol.bimetal import curvature  # noqa: E402
from simcase import Document, run  # noqa: E402

L, W = 10.0, 1.0                                     # mm: the quarter strip is [0, L] x [0, W]
LAYERS = (("a", 0.3, 200e9, 12e-6), ("b", 0.4, 70e9, 23e-6), ("c", 0.3, 120e9, 17e-6))  # mm, Pa, 1/K
DT = 50.0
SIZES = ("0.4 mm", "0.2 mm", "0.1 mm")


def strip(size):
    features, z = [], 0.0
    for name, t, _e, _a in LAYERS:
        features.append({"name": name, "type": "box", "xmin": 0, "xmax": L, "ymin": 0, "ymax": W,
                         "zmin": z, "zmax": z + t, "material": name})
        z += t
    features.append({"name": "patch", "type": "box", "xmin": 0, "xmax": 0.5, "ymin": 0, "ymax": 0.5,
                     "zmin": 0, "zmax": LAYERS[0][1], "material": "a"})
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": L, "ymin": 0, "ymax": W, "zmin": 0, "zmax": z},
            "background": {"material": None}, "features": features}
    materials = {name: {"thermal_conductivity": "10 W/(m K)", "youngs_modulus": f"{e / 1e9:g} GPa",
                        "poisson_ratio": 0, "linear_expansion_coefficient": f"{a * 1e6:g} ppm/K"}
                 for name, _t, e, a in LAYERS}
    return {"openphysics": "0.3", "name": "TS5 three-layer strip",
            "geometry": {"version": 1, "components": {"strip": comp}}, "materials": materials,
            "physics": {"s": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                              "prescribed_temperature": {"z0": f"{300 + DT} K"},
                              "supports": {"x0": "roller", "y0": "roller", "patch.z0": "roller"}}},
            "mesh": {"element_size": size}}


def fitted_curvature(result):
    x = result.mesh.nodes
    top = np.isclose(x[:, 2], x[:, 2].max()) & (x[:, 0] <= L / 2 * 1e-3)
    a = np.column_stack([np.ones(top.sum()), -x[top, 0] ** 2 / 2, -x[top, 1] ** 2 / 2])
    coef, *_ = np.linalg.lstsq(a, result.displacement[top, 2], rcond=None)
    return float(coef[1])


def test_ts5_three_layer_strip_curvature_is_recorded():
    reference = curvature(thickness=[t * 1e-3 for _n, t, _e, _a in LAYERS],
                          youngs_modulus=[e for *_x, e, _a in LAYERS],
                          linear_expansion_coefficient=[a for *_x, a in LAYERS], temperature_change=DT).curvature
    rows = []
    for size in SIZES:
        result = run(Document.from_dict(strip(size)), verbose=False)
        kappa = fitted_curvature(result)
        rows.append({"element_size": size, "tetrahedra": int(result.mesh.num_tets), "curvature": kappa,
                     "relative_error": abs(kappa - reference) / abs(reference)})
    h = np.array([float(r["element_size"].split()[0]) for r in rows])
    e = np.array([r["relative_error"] for r in rows])
    slope = float(np.polyfit(np.log(h), np.log(e), 1)[0]) if np.all(e > 0) else None
    print("TS5", json.dumps({"reference_curvature": reference, "rows": rows, "slope": slope}))
