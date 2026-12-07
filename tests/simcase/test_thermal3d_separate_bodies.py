# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A separate body with no temperature condition, in the 3D heat kinds.

Rule (registered 2026-12-07 before the results):

- The steady kinds (thermal.steady3d, joule.steady3d) refuse, before any solve, a separate body that has
  no prescribed temperature and no convection with h > 0: E-CONTRACT at
  ``physics.<name>.prescribed_temperature``, naming the body by its regions, in the words of the
  thermal-stress kind (``thermal3d.check_anchors``, shared). They used to reach galerkin, whose refusal
  named the body by a component number ("components [1] have neither") at ``physics.<name>``.
- The transient kinds (thermal.transient3d, joule.transient3d) solve it: its capacity sets its
  temperature from the initial one, so refusing it would refuse a well-posed problem. Check against the
  exact answer: a uniform source q on an insulated body at a uniform initial T0 gives
  T(t) = T0 + q t / C at every node. P1 capacity and load integrate a uniform rise exactly and implicit
  Euler is exact for a rise linear in time, so the bound is rounding: 1e-10 of the rise, on two mesh
  sizes; the body's stored heat 1^T M T rises by q V t to a relative 1e-10.
"""

import copy

import numpy as np
import pytest

from simcase import Document, DocumentError, run

KEYS = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
K, C, SIGMA = 10.0, 1e6, 1e3                     # W/(m K), J/(m^3 K), S/m
TWO = {"a": (0, 1, 0, 1, 0, 1), "b": (0, 1, 0, 1, 1.5, 2)}          # mm; b is 0.5 mm above a
THREE = {**TWO, "c": (0, 1, 0, 1, 2.5, 3)}
TIMES = [0.0, 0.1, 0.2]


def doc(physics, boxes=TWO, h="0.25 mm", times=None):
    lo = np.min([b[0::2] for b in boxes.values()], axis=0)
    hi = np.max([b[1::2] for b in boxes.values()], axis=0)
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": dict(zip(KEYS, (lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]))),
            "background": {"material": None},
            "features": [{"name": n, "type": "box", **dict(zip(KEYS, map(float, b))), "material": "m"}
                         for n, b in boxes.items()]}
    data = {"openphysics": "0.3", "name": "separate bodies", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"m": {"thermal_conductivity": f"{K} W/(m K)", "volumetric_heat_capacity": f"{C} J/(m^3 K)",
                                "electrical_conductivity": f"{SIGMA} S/m"}},
            "physics": {"h": physics}, "mesh": {"element_size": h}}
    if times is not None:
        data["study"] = {"type": "transient", "time": {"unit": "s", "values": list(times)}}
    return data


def refusal(data):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return err.value.code, err.value.path, str(err.value)


ONE = ("physics.h.prescribed_temperature: b is a separate body with no fixed temperature and no convection, so "
       "its temperature is not set; give one of its faces a prescribed_temperature or a convection, or join it by "
       "a face to a body that has one.")
SEVERAL = ("physics.h.prescribed_temperature: b and c are separate bodies with no fixed temperature and no "
           "convection, so their temperature is not set; give each one a face with a prescribed_temperature or a "
           "convection, or join each by a face to a body that has one.")
STEADY = {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}
JOULE = {"type": "joule.steady3d", "prescribed_electric_potential": {"x0": "1 mV", "x1": "0 V"},
         "prescribed_temperature": {"z0": "300 K"}}


@pytest.mark.parametrize("physics", [STEADY, JOULE], ids=["thermal.steady3d", "joule.steady3d"])
def test_a_steady_kind_names_a_separate_body_with_no_temperature(physics):
    assert refusal(doc(physics)) == ("E-CONTRACT", "physics.h.prescribed_temperature", ONE)
    assert refusal(doc(physics, THREE)) == ("E-CONTRACT", "physics.h.prescribed_temperature", SEVERAL)


def test_a_steady_kind_solves_once_each_body_has_a_temperature():
    result = run(Document.from_dict(doc({**STEADY, "prescribed_temperature": {"z0": "300 K", "b.z1": "310 K"}})),
                 verbose=False)
    assert np.isfinite(result.temperature).all()


@pytest.mark.parametrize("h, refused", [(25.0, False), (0.0, True)])
def test_a_convection_holds_a_body_only_with_a_positive_coefficient(h, refused):
    data = doc({**JOULE, "convection": {"b.z1": {"heat_transfer_coefficient": f"{h} W/(m^2 K)",
                                                 "ambient_temperature": "290 K"}}})
    if refused:
        assert refusal(data) == ("E-CONTRACT", "physics.h.prescribed_temperature", ONE)
    else:
        assert np.isfinite(run(Document.from_dict(data), verbose=False).temperature).all()


def _uniform_rise(result, q, label):
    """Every node of b at 300 K + q t / C, and b's stored heat up by q V t."""
    mesh = result.mesh
    on_b = mesh.nodes[:, 2] > 1.25e-3
    T = np.asarray(result.temperature)
    t = np.asarray(result.time)
    exact = 300.0 + q * t / C
    rise = q * t[-1] / C
    error = np.abs(T[:, on_b] - exact[:, None]).max() / rise
    in_b = mesh.nodes[mesh.tets].mean(axis=1)[:, 2] > 1.25e-3
    volume = float(mesh.volumes()[in_b].sum())
    print(f"{label}: max |T - (T0 + q t / C)| / rise {error:.3e} (rise {rise:.3e} K, {on_b.sum()} nodes of b)")
    assert error <= 1e-10
    assert abs(volume - 0.5e-9) <= 1e-12 * 0.5e-9
    return volume


@pytest.mark.parametrize("h", ["0.5 mm", "0.25 mm"])
def test_a_transient_kind_heats_a_separate_body_at_q_t_over_c(h):
    q = 1e6
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
               "heat_source_density": {"a": f"{q} W/m^3", "b": f"{q} W/m^3"}}
    result = run(Document.from_dict(doc(physics, h=h, times=TIMES)), verbose=False)
    volume = _uniform_rise(result, q, f"thermal.transient3d h={h}")
    # b's share of the stored heat: 1^T M T over b alone is C V T for a uniform T
    stored = C * volume * np.asarray(result.temperature)[:, result.mesh.nodes[:, 2] > 1.25e-3].mean(axis=1)
    assert np.abs(np.diff(stored) - q * volume * np.diff(TIMES)).max() <= 1e-10 * q * volume * TIMES[-1]


def test_a_transient_joule_kind_heats_a_separate_body_at_sigma_e2_t_over_c():
    E = 1.0                                     # V/m: 1 mV across the 1 mm boxes
    physics = {"type": "joule.transient3d", "initial_temperature": "300 K",
               "prescribed_electric_potential": {"x0": "1 mV", "x1": "0 V"}, "prescribed_temperature": {"z0": "300 K"},
               "iteration": {"temperature_tolerance": "1e-10 K"}}
    result = run(Document.from_dict(doc(physics, h="0.5 mm", times=TIMES)), verbose=False)
    _uniform_rise(result, SIGMA * E ** 2, "joule.transient3d")
