# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The registered gates of tests/simcase/test_joule_steady3d_temperature.py that FAIL, asserted as registered.

Registered 2026-12-07 before the results (HQ work/openphysics-joule3d-temperature-conductivity.md):
- G-K1 and G-K2 on the meshloom route (a box), h = 1.25, 0.625, 0.3125 mm: every successive order >= 1.8
  (measured 1.49 and 1.91 for G-K1, 1.32 and 1.81 for G-K2);
- G-K3 a block with a void hole, h = 0.5 and 0.25 mm: decreasing and <= 5e-3 theta_max at 0.25 mm (1.6e-2, 6.9e-3);
- G-alpha0 alpha = 0: at most 2 iterations (32: relaxation 0.5 halves the defect from the 50 K start).
This file fails; it is kept as its own commit outside the landing batch (the coordinating session's rule for
failed gates). Do not change the numbers here.
"""

import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

pytest.importorskip("meshloom")
sys.path.insert(0, str(Path(__file__).parent))
from simcase import Document, run  # noqa: E402
from test_joule_steady3d_temperature import ALPHA, S0, SIGMA, V, doc, kohlrausch_error, theta_k  # noqa: E402

BOX = [{"name": "rod", "type": "box", "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 10,
        "material": "cu"}]
HOLE = [{"name": "blk", "type": "box", "xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 2,
         "material": "cu"},
        {"name": "hole", "type": "box", "xmin": 1.5, "xmax": 2.5, "ymin": 1, "ymax": 3, "zmin": 0.5, "zmax": 1.5,
         "material": None}]


def _orders(errors):
    return [math.log2(a/b) for a, b in zip(errors, errors[1:])]


def test_gk1_gk2_orders_on_the_meshloom_route():
    sigma = lambda phi: S0/(1+ALPHA*theta_k(phi))             # noqa: E731
    reference = 1e-6/1e-2*quad(sigma, 0, V, epsabs=0, epsrel=1e-13)[0]
    k1, k2 = [], []
    for h in (1.25, 0.625, 0.3125):
        r = run(Document.from_dict(doc(h, feats=BOX)), verbose=False)
        assert r.route == "meshloom"
        k1.append(kohlrausch_error(r))
        k2.append(abs(r.inward_current["z0"]-reference)/reference)
    assert min(_orders(k1)) >= 1.8 and min(_orders(k2)) >= 1.8, (k1, k2)


def test_gk3_the_block_with_a_hole():
    errors = []
    for h in (0.5, 0.25):
        d = doc(h, feats=HOLE, dom=(0, 4, 0, 4, 0, 2))
        d["physics"]["j"]["prescribed_electric_potential"] = {"x0": f"{V!r} V", "x1": "0 V"}
        d["physics"]["j"]["prescribed_temperature"] = {"x0": "300 K", "x1": "300 K"}
        errors.append(kohlrausch_error(run(Document.from_dict(d), verbose=False)))
    assert errors[1] < errors[0] and errors[1] <= 5e-3, errors


def test_galpha0_iterations():
    zero = dict(SIGMA, resistivity_temperature_coefficient="0 1/K")
    r = run(Document.from_dict(doc(0.625, sigma=zero)), verbose=False)
    assert len(r.nonlinear.history) <= 2
    assert np.isfinite(r.temperature).all()
