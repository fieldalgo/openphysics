# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.modes3d studies, recorded only (no gate).

- FE11 (pre-registered 2026-12-04): a compact steel cube held on z0, meshed to just under the
  100,000-unknown bound, solved for 12 and for 100 modes, each in a fresh Python process: the wall time of
  the run and the process's peak resident memory are printed. Stop condition: a peak above 4 GB.
- FE2 on the meshloom route and the square cantilever's split (recorded after the registered FE2 and FE6
  gates failed, 2026-12-04): the cantilever of FE2 as a box feature, x0 fixed, at thickness/3, /6 and /9,
  with the signed errors against Euler-Bernoulli and the change of each frequency from /6 to /9; and the
  relative gap between the two bending frequencies of a 0.12 x 0.012 x 0.012 m cantilever at 2 mm on the
  extrude and meshloom routes.

Measured 2026-12-04 (Linux, a four-core Intel Xeon at 2.30 GHz with 15 GB): FE11 at 94,683 unknowns (the
cube at 31.5 mm), 12 modes in 347 s with a 3.81 GB peak, 100 modes in 319 s with 3.82 GB; below the stop.
FE2 on meshloom: mode 2 at +3.24, -0.09 and -0.81 %, changing by -0.72 % from /6 to /9 (extrude: -0.41 %).
The square cantilever's pair: 2.6 % apart on extrude, 9.0e-4 on meshloom.
"""

import json
import subprocess
import sys
import textwrap

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from process_memory import child_env  # noqa: E402
from simcase import Document, run  # noqa: E402

import test_mechanics_modes3d as fe  # noqa: E402

CUBE = textwrap.dedent('''
    import json, sys, time
    from process_memory import peak_rss_bytes
    from simcase import Document, run
    side, size, count = float(sys.argv[1]), sys.argv[2], int(sys.argv[3])
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    comp = {"dimension": "3d", "length_unit": "m", "domain": dict(zip(keys, (0, side, 0, side, 0, side))),
            "background": {"material": None},
            "features": [{"name": "cube", "type": "box", **dict(zip(keys, (0, side, 0, side, 0, side))),
                          "material": "steel"}]}
    doc = {"openphysics": "0.3", "name": "cube", "geometry": {"version": 1, "components": {"c": comp}},
           "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
           "physics": {"s": {"type": "mechanics.modes3d", "supports": {"z0": "fixed"}, "mode_count": count}},
           "mesh": {"element_size": size}}
    t0 = time.perf_counter()
    result = run(Document.from_dict(doc), verbose=False)
    seconds = time.perf_counter() - t0
    peak = peak_rss_bytes()
    print(json.dumps({"unknowns": 3 * result.mesh.num_nodes, "seconds": seconds, "peak_bytes": peak,
                      "solve_seconds": result.timings["solve"], "lowest_hz": float(result.frequency[0])}))
''')


@pytest.mark.parametrize("count", [12, 100])
def test_fe11_time_and_peak_memory_at_the_size_bound(count):
    out = subprocess.run([sys.executable, "-c", CUBE, "1.0", "0.0315 m", str(count)], capture_output=True,
                         text=True, timeout=3600, env=child_env())
    assert out.returncode == 0, out.stderr[-2000:]
    got = json.loads(out.stdout.strip().splitlines()[-1])
    print(f"FE11 {count} modes: {got['unknowns']:,} unknowns, run {got['seconds']:.1f} s (solve "
          f"{got['solve_seconds']:.1f} s), peak RSS {got['peak_bytes'] / 2**30:.2f} GiB "
          f"(stop condition 4 GB; recorded, not asserted)")


def test_fe2_on_the_meshloom_route_is_recorded():
    analytic = fe.BETA ** 2 / (2 * np.pi * fe.L2 ** 2) * np.sqrt(fe.E2 / (12 * fe.RHO2)) * np.array([fe.H2, fe.W2])
    frequencies = []
    for divisions in (3, 6, 9):
        doc = fe._bar(fe.L2, fe.W2, fe.H2, f"{fe.H2 / divisions * 1e3!r} mm", (fe.E2, 0.0, fe.RHO2), {"x0": "fixed"}, 2)
        comp = doc["geometry"]["components"]["c"]
        comp["features"] = [{"name": "bar", "type": "box", "xmin": 0, "xmax": fe.L2, "ymin": 0, "ymax": fe.W2,
                             "zmin": 0, "zmax": fe.H2, "material": "bar"}]
        result = run(Document.from_dict(doc), verbose=False)
        assert result.route == "meshloom"
        frequencies.append(result.frequency)
        print(f"FE2 meshloom thickness/{divisions}: tetrahedra {result.mesh.num_tets}, signed errors "
              f"{(result.frequency / analytic - 1).tolist()}")
    print(f"FE2 meshloom change from /6 to /9: {(frequencies[2] / frequencies[1] - 1).tolist()}")


@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_the_square_cantilevers_bending_pair_is_split_by_the_mesh(route):
    doc = fe._bar(0.12, 0.012, 0.012, "2 mm", (70e9, 0.0, 2700.0), {"left": "fixed"}, 3)
    if route == "meshloom":
        doc["geometry"]["components"]["c"]["features"] = [
            {"name": "bar", "type": "box", "xmin": 0, "xmax": 0.12, "ymin": 0, "ymax": 0.012, "zmin": 0,
             "zmax": 0.012, "material": "bar"}]
        doc["physics"]["s"]["supports"] = {"x0": "fixed"}
    result = run(Document.from_dict(doc), verbose=False)
    f = result.frequency
    print(f"square cantilever, {route}: {f[:2].tolist()} Hz, split {(f[1] - f[0]) / f[1]:.3g}, "
          f"close_pairs {result.close_pairs()}")
