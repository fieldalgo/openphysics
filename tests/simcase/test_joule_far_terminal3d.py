# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``galerkin.solve_steady_electric_3d`` reaction currents at a terminal far from the datum, on the
meshes of ``joule.steady3d`` and ``joule.transient3d``.

Before this change, every terminal current came from ``K @ increment`` on the terminal's nodes,
with the potential measured from one datum (the lowest-numbered fixed node). A good conductor held
far from the datum stores potentials near its terminal value. The true drop across it, I R, falls
below their resolution once a poor conductor in series carries a tiny current, so that terminal's
reaction keeps an absolute rounding floor of about eps sum |K| |increment|. The electric power
balance then fails from a conductivity ratio of about 1e5 to 1e7, depending on the geometry,
although the potentials are right. Each terminal's current now comes from a solve with the datum at
that terminal, using the same factorization.

Pre-registered (2026-11-29; a miss is recorded as failed, and no gate moves):

1. Three-layer stack (h = 0.8 mm; 1, core, 0.5 S/m; 1 V across z0-z1) at core 1e-7, 1e-10 and
   1e-14 S/m: I at each terminal against the series formula <= 1e-12 relative, electric power
   balance <= 1e-10. Core 1e-20 S/m is reported only.
2. The two-layer bar of the transient ladder (10 S/m and an oxide, 0.1 m each, h = 0.025 m, 2 V),
   with the oxide at the datum (z0) end, at oxide 1e-4, 1e-5, 1e-7, 1e-10 and 1e-14 S/m (1e-4 and 1e-5
   are where it failed before this change): the same two gates. 1e-20 S/m is reported only.
3. (Measured once against the previous solver; not a test here.) V, E, J.E and T bit-identical on
   JH1-JH5 and the ratio <= 1e6 ladder, on the steady and the transient path.
4. Non-datum terminal currents within 1e-12 relative of their old values (measured once). On
   two-terminal cases, I_other = -I_datum to <= 1e-14 relative (here).
5'. Three terminals at three potentials (re-registered after (5) failed on its reference): a five-layer
   stack (1 S/m conductors, 1e-15 S/m insulators, 1, 0.5, 1, 0.5, 1 mm, 10 x 10 mm; z0 at 1 V, the
   middle conductor's outer x face at 0.3 V, z1 at 0 V). The sum of the three currents <= 1e-12 of the
   largest; each current against the closed form <= 1e-10 relative. The closed form treats the middle
   conductor as equipotential: the series current from z0 through the lower conductor and the lower
   insulator is (1 - 0.3) / (R_lower + R_ins), the one from z1 (0 - 0.3) / (R_upper + R_ins), the middle
   terminal's minus their sum. Its model error, fixed before measuring: the side terminal's current,
   about 0.4 / R_ins = 8e-17 A (R_ins = 0.5 mm / (1e-15 S/m x 1e-4 m^2) = 5e15 ohm), spreads laterally
   across the middle layer, R_lateral ~ 10 mm / (1 S/m x 1 mm x 10 mm) = 1e3 ohm, so the layer is
   equipotential to about 8e-14 V, 2.7e-13 of the 0.3 V difference: <= 1e-12. The measured spread of V
   on the middle conductor is reported next to the currents. (With 1e-12 S/m insulators that spread
   was 4.05e-11 V, the closed form's own error about 1.3e-10, and (5) failed on it.)
7. The stack at h = 0.8, 0.5 and 0.4 mm and the two-layer rod in both orientations, at every gated
   ratio of 1 and 2: the same two gates.
6. (Reported only, not a test.) Solve time and peak memory on the largest joule test mesh.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin import Mesh3D  # noqa: E402
from galerkin.electric3d import solve_steady_electric_3d  # noqa: E402
from simcase import build_joule3d_mesh  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import test_joule_steady3d as steady  # noqa: E402
import test_joule_transient3d as transient  # noqa: E402

AREA_STACK = 1e-4          # 10 x 10 mm
THICK_STACK = [1e-3, 0.5e-3, 1e-3]


def _electric(mesh, sigma, volts):
    return solve_steady_electric_3d(mesh, electrical_conductivity={r: sigma[r] for r in mesh.region_names},
                                    prescribed_electric_potential=volts)


def _balance(result):
    return abs(result.joule_power - result.inward_electric_power) / max(result.joule_power,
                                                                         abs(result.inward_electric_power))


def _stack(core, h_mm=0.8):
    data = steady._ladder(core)
    data["mesh"]["element_size"] = f"{h_mm} mm"
    mesh = build_joule3d_mesh(data)
    sigma = {"lower": 1.0, "core": float(core), "upper": 0.5}
    resistance = sum(t / (s * AREA_STACK) for t, s in zip(THICK_STACK, [1.0, float(core), 0.5]))
    return mesh, sigma, {"z0": 1.0, "z1": 0.0}, 1.0 / resistance


def _flipped_bar(oxide):
    data = transient.bar(4, sigma="10 S/m")
    data["geometry"]["components"]["bar"]["features"][0]["layers"] = [
        {"name": "oxide", "thickness": 0.1, "material": "oxide"}, {"name": "rod", "thickness": 0.1, "material": "rod"}]
    data["materials"]["oxide"] = dict(data["materials"]["rod"], electrical_conductivity=f"{oxide} S/m")
    mesh = build_joule3d_mesh(data)
    area = transient.W ** 2
    resistance = 0.1 / (float(oxide) * area) + 0.1 / (10.0 * area)
    return mesh, {"oxide": float(oxide), "rod": 10.0}, {"z0": transient.V, "z1": 0.0}, transient.V / resistance


def _far_bar(oxide):
    """The two-layer bar with the oxide at the z1 end, away from the datum terminal (the measured ladder)."""
    data = transient.two_layer_rod(f"{oxide} S/m")
    mesh = build_joule3d_mesh(data)
    area = transient.W ** 2
    resistance = 0.1 / (float(oxide) * area) + 0.1 / (10.0 * area)
    return mesh, {"oxide": float(oxide), "rod": 10.0}, {"z0": transient.V, "z1": 0.0}, transient.V / resistance


def _datum_first(mesh, volts):
    """The terminal holding the lowest-numbered fixed node (the solver's datum), then the other one."""
    first = {k: int(np.unique(mesh.tagged_faces[k]).min()) for k in volts}
    return sorted(volts, key=first.get)


# ----------------------------------------------------------------------------- 1 and 2

GATED = ["1e-7", "1e-10", "1e-14"]


def _case(case, value, h_mm=0.8):
    if case == "stack":
        return _stack(value, h_mm)
    return _flipped_bar(value) if case == "flipped bar" else _far_bar(value)


@pytest.mark.parametrize("case, value, h_mm", [("stack", v, 0.8) for v in GATED]
                         + [("flipped bar", v, None) for v in ["1e-4", "1e-5"] + GATED]
                         + [("stack", v, h) for h in (0.5, 0.4) for v in GATED]
                         + [("far bar", v, None) for v in GATED])
def test_a_poor_conductor_in_series_gives_exact_terminal_currents(case, value, h_mm):
    mesh, sigma, volts, current = _case(case, value, h_mm or 0.8)
    result = _electric(mesh, sigma, volts)
    errors = {k: abs(sign * result.inward_current[k] - current) / current
              for k, sign in zip(volts, (1.0, -1.0))}
    print(f"{case} {value} S/m{f' h {h_mm} mm' if h_mm else ''}: I errors " + ", ".join(f"{k} {e:.2e}" for k, e in errors.items())
          + f"; balance {_balance(result):.2e}")
    assert max(errors.values()) <= 1e-12
    assert _balance(result) <= 1e-10


@pytest.mark.parametrize("case", ["stack", "flipped bar"])
@pytest.mark.parametrize("ratio", ["1e17", "1e20", "1e23"])
def test_past_the_gated_range_a_run_either_balances_or_is_refused_by_name(case, ratio):
    """At any ratio the kind ends one of two ways: a result whose values are finite and whose balance checks
    passed, or the refusal of a failed balance; never a bare exception. Which one, at a given ratio past 1e14, depends on
    the geometry and may depend on the CPU, so it is printed as a report, not asserted."""
    from simcase import Document, DocumentError, run
    if case == "stack":
        data, low = steady._ladder(f"{1 / float(ratio):g}"), "core"
    else:
        data, low = transient.flipped_rod(f"{10 / float(ratio):g} S/m"), "oxide"
    try:
        result = run(Document.from_dict(data), verbose=False)
    except DocumentError as err:
        assert (err.code, err.path) == ("E-DOMAIN", "physics.joule")
        assert err.diagnostics[0].message.endswith("(electric solve failed discrete power balance); check the "
                                                   "material and boundary values for numbers far apart in size.")
        print(f"report: {case} at {ratio}: refused by name")
        return
    temperature = np.asarray(result.temperature)
    assert np.all(np.isfinite(temperature)) and np.all(temperature > 0)
    print(f"report: {case} at {ratio}: runs")


# ----------------------------------------------------------------------------- 4

@pytest.mark.parametrize("case, value", [("stack", c) for c in ("1e-2", "1e-4", "1e-6", "1e-10")]
                         + [("flipped bar", c) for c in ("10", "1e-3", "1e-10")])
def test_two_terminal_currents_are_opposite(case, value):
    mesh, sigma, volts, _current = (_stack if case == "stack" else _flipped_bar)(value)
    result = _electric(mesh, sigma, volts)
    datum, other = _datum_first(mesh, volts)
    gap = abs(result.inward_current[other] + result.inward_current[datum]) / abs(result.inward_current[datum])
    print(f"{case} {value} S/m: datum {datum}, |I_{other} + I_{datum}| / |I_{datum}| = {gap:.2e}")
    assert gap <= 1e-14


# ----------------------------------------------------------------------------- 5

FIVE = [("lower", 1.0e-3), ("ins1", 0.5e-3), ("middle", 1.0e-3), ("ins2", 0.5e-3), ("upper", 1.0e-3)]
SIGMA_GOOD, SIGMA_POOR = 1.0, 1e-15


def _five_layers():
    data = steady.layered(0.8)
    data["geometry"]["components"]["pkg"]["domain"]["zmax"] = sum(t for _n, t in FIVE) * 1e3
    data["geometry"]["components"]["pkg"]["features"][0]["layers"] = [
        {"name": n, "thickness": t * 1e3, "material": n} for n, t in FIVE]
    data["materials"] = {n: {"electrical_conductivity": f"{SIGMA_POOR if n.startswith('ins') else SIGMA_GOOD} S/m",
                             "thermal_conductivity": "1 W/(m K)"} for n, _t in FIVE}
    mesh = build_joule3d_mesh(data)
    # the middle conductor's part of the outer "right" face becomes its own terminal
    z = mesh.nodes[:, 2]
    lo, hi = FIVE[0][1] + FIVE[1][1], FIVE[0][1] + FIVE[1][1] + FIVE[2][1]
    right = mesh.tagged_faces["right"]
    inside = np.all((z[right] >= lo - 1e-12) & (z[right] <= hi + 1e-12), axis=1)
    faces = {k: v for k, v in mesh.tagged_faces.items() if k != "right"}
    faces["middle_side"], faces["right"] = right[inside], right[~inside]
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=list(mesh.region_names),
                  tagged_faces=faces)
    return mesh, {n: (SIGMA_POOR if n.startswith("ins") else SIGMA_GOOD) for n, _t in FIVE}


def test_three_terminals_at_three_potentials():
    mesh, sigma = _five_layers()
    volts = {"z0": 1.0, "middle_side": 0.3, "z1": 0.0}
    result = _electric(mesh, sigma, volts)
    r_ins = FIVE[1][1] / (SIGMA_POOR * AREA_STACK)
    i_z0 = (1.0 - 0.3) / (FIVE[0][1] / (SIGMA_GOOD * AREA_STACK) + r_ins)
    i_z1 = (0.0 - 0.3) / (FIVE[4][1] / (SIGMA_GOOD * AREA_STACK) + r_ins)
    expected = {"z0": i_z0, "z1": i_z1, "middle_side": -(i_z0 + i_z1)}
    got = result.inward_current
    total = abs(sum(got.values())) / max(abs(v) for v in got.values())
    errors = {k: abs(got[k] - expected[k]) / abs(expected[k]) for k in expected}
    reg = np.asarray(mesh.regions)
    middle = np.unique(mesh.tets[reg == list(mesh.region_names).index("middle")])
    spread = float(np.ptp(result.electric_potential[middle]))
    print(f"three terminals ({mesh.num_nodes} nodes, datum {_datum_first(mesh, volts)[0]}; spread of V on the middle "
          f"conductor {spread:.2e} V, bound 8e-14 V): currents "
          + ", ".join(f"{k} {got[k]:.15e} A" for k in volts) + f"; |sum| / max {total:.2e}; errors "
          + ", ".join(f"{k} {e:.2e}" for k, e in errors.items()) + f"; balance {_balance(result):.2e}")
    assert total <= 1e-12
    assert max(errors.values()) <= 1e-10
