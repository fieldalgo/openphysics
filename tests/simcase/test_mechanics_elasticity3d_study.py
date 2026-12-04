# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""ME7 and ME8 (study, recorded only, no gate) for mechanics.elasticity3d.

Pre-registered 2026-12-04, before measuring:

- ME7: a cantilever 10 x 1 x 1 mm (E = 200 GPa, nu = 0.3), fixed on its left end, a shear traction of
  1 MPa along -z on its right end, at 0.5, 0.25 and 0.125 mm. The mean z displacement of the right end
  is printed against the Euler-Bernoulli tip deflection P L^3 / (3 E I), with the error and its slope
  per halving. Linear tetrahedra are stiff in bending, so the error is expected to be large on coarse
  meshes; nothing is asserted about it. (Shear deformation adds about 1 % to the Euler-Bernoulli
  value at this L / h; the printed error includes it.)
- ME8: the free residual over the backstop's scale (the backstop's ratio) on the two strips
  that set the 1e-8 line for mechanics.thermoelastic3d (40 x 0.2 x 0.1 mm, solved; 360 x 0.2 x 0.01 mm,
  refused), loaded by a 1 kPa shear traction along -z on the free end instead of heat, at 0.2, 0.1 and
  0.05 mm. The ratio is printed with the backstop switched off. Stop condition: a ratio above 1e-8 on
  the 40 mm strip (held at one end, L / t = 400) would mean the line refuses sound loaded documents.
  A mesh over the unknown bound is printed as refused (E-MESH-COUNT).

ME8 met its stop condition with the registered scale, max |applied_force|: 7.9e-7, 1.4e-6 and 2.0e-6 on the
40 mm strip, 0.22 on the 360 mm strip at 0.2 mm. The scale became (post hoc, 2026-12-04) the largest stress
times an element area, ``mechanics3d._load_scale``: 1.25e-9, 1.42e-9 and 1.68e-9, and 9.56e-6. Against the
largest reaction the ratios were 6.7e-10, 1.4e-9, 1.6e-9 and 7.8e-7.
"""

import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402
from simcase import mechanics3d  # noqa: E402

E, NU = 200e9, 0.3
L7, H7 = 10.0, 1.0                                    # mm
T7 = 1e6                                              # Pa


def _bar(length, width, layers, size, materials, traction):
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": length, "ymin": 0, "ymax": width, "zmin": 0,
                       "zmax": sum(t for _n, t, _m in layers)},
            "background": {"material": None},
            "features": [{"name": "bar", "type": "layers", "z0": 0, "layers": [
                {"name": n, "thickness": t, "material": m} for n, t, m in layers]}]}
    return {"openphysics": "0.3", "name": "cantilever", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {m: {"youngs_modulus": f"{e / 1e9:g} GPa", "poisson_ratio": nu}
                          for m, (e, nu) in materials.items()},
            "physics": {"s": {"type": "mechanics.elasticity3d", "supports": {"left": "fixed"},
                              "traction": {"right": ["0 Pa", "0 Pa", f"{-traction!r} Pa"]}}},
            "mesh": {"element_size": f"{size} mm"}}


def test_me7_cantilever_tip_deflection_is_recorded():
    area, inertia = (H7 * 1e-3) ** 2, (H7 * 1e-3) ** 4 / 12
    reference = T7 * area * (L7 * 1e-3) ** 3 / (3 * E * inertia)
    errors = []
    for size in (0.5, 0.25, 0.125):
        result = run(Document.from_dict(_bar(L7, H7, [("beam", H7, "steel")], size, {"steel": (E, NU)}, T7)),
                     verbose=False)
        tip = np.unique(result.mesh.tagged_faces["right"])
        deflection = -float(result.displacement[tip, 2].mean())
        errors.append(abs(deflection - reference) / reference)
        print(f"ME7 h {size} mm: tetrahedra {result.mesh.num_tets}, tip {deflection:.6g} m, Euler-Bernoulli "
              f"{reference:.6g} m, error {errors[-1]:.4g}")
    slopes = [math.log2(errors[i] / errors[i + 1]) for i in range(2)]
    print(f"ME7 error slopes per halving: {slopes[0]:.3g}, {slopes[1]:.3g}")


STRIPS = {"40 x 0.2 x 0.1 mm": (40.0, 0.1), "360 x 0.2 x 0.01 mm": (360.0, 0.01)}


@pytest.mark.parametrize("strip", list(STRIPS))
def test_me8_free_residual_ratio_is_recorded_on_the_strips(strip, monkeypatch):
    monkeypatch.setattr(mechanics3d, "RESIDUAL_TOLERANCE", math.inf)
    length, thickness = STRIPS[strip]
    materials = {"a": (200e9, 0.3), "b": (70e9, 0.33)}
    ratios = []
    for size in (0.2, 0.1, 0.05):
        data = _bar(length, 0.2, [("lower", thickness / 2, "a"), ("upper", thickness / 2, "b")], size, materials, 1e3)
        try:
            result = run(Document.from_dict(data), verbose=False)
        except DocumentError as err:
            print(f"ME8 {strip} at {size} mm: refused {err.code} {err.path}")
            continue
        a = result.arrays()
        fixed = dict.fromkeys(zip(a["prescribed_node_ids"].tolist(), a["prescribed_components"].tolist()), 0.0)
        ratio = mechanics3d.free_residual_ratio(result.solid, fixed, mechanics3d._load_scale(result.mesh, result.solid))
        ratios.append(ratio)
        print(f"ME8 {strip} at {size} mm: {3 * result.mesh.num_nodes} unknowns, free residual {ratio:.3g} of the load")
    if ratios:
        print(f"ME8 {strip}: largest ratio {max(ratios):.3g} (the line is 1e-8; recorded, not asserted)")
