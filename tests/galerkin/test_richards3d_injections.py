# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The fault injections of the 3D Richards registration (section 7): each fault is put into a scratch copy of
galerkin.richards3d (richards3d_cases.injected; the product file is not changed) or, where the fault is a choice of
the caller (I7, I8), into the case, and the gate it targets must fail by at least the registered factor (measured
over bound, or the shortfall of a ">=" bound). I9 is a fault of the reference and is in
test_richards3d_references.py. Each factor is printed and recorded.
"""
import math

import numpy as np
import pytest

import richards3d_cases as c
import richards_references as rr
from galerkin.thermal3d import solve_steady_heat_3d
from test_richards3d import celia_measures, rotation_gaps, sp1_measures


def report(record_property, name, value):
    record_property(name, value)
    print(f"{name}: {value}")


def test_i1_head_form_storage_fails_m1_on_cel(record_property):
    engine = c.injected(
        ("        W_old = problem.local(h, need_derivatives=False)[0]\n", "        W_old = h.copy()\n"),
        ("            store = self.storage_terms(W, W_old, dt)\n",
         "            store = self.scatter(self.vol[:, None] / 4.0 * C * (h[self.tets] - W_old[self.tets])) / dt\n"))
    mesh, r, area = c.celia(engine=engine)
    m1 = float(np.max(np.abs(r.mass_balance_residual)))
    report(record_property, "i1", {"m1": m1, "factor": m1 / 1e-9, "celia_ratio_minus_1": celia_measures(mesh, r, area)["ratio_minus_1"]})
    assert m1 / 1e-9 >= 1e6


def test_i2_gravity_from_gz_only_fails_ex2r_and_rot(record_property):
    engine = c.injected(("self.gload = self.vol[:, None] * np.einsum(\"tid,d->ti\", self.grad, gravity)",
                         "self.gload = self.vol[:, None] * np.einsum(\"tid,d->ti\", self.grad, gravity * [0.0, 0.0, 1.0])"))
    _, r = c.unit_gradient_tilted(-1.0, engine=engine)
    error = float(np.max(np.abs(np.asarray(r.pressure_head) - math.log(0.5))))
    head, rates = rotation_gaps(c.tracy_steady(8)[1], c.tracy_steady(8, rotate=True, engine=engine)[1])
    report(record_property, "i2", {"ex2r_error_m": error, "factor": error / 1e-10, "rot_trs8_head": head,
                                   "rot_trs8_rates": rates})
    assert error / 1e-10 >= 1e6 and head > 1e-9


def test_i3_conductivity_from_three_nodes_fails_lay(record_property):
    engine = c.injected(("        Ke = K.mean(axis=1)\n        e = ", "        Ke = K[:, :3].mean(axis=1)\n        e = "),
                        ("local = local + e[:, :, None] * (dK[:, None, :] / 4.0)",
                         "local = local + e[:, :, None] * (np.concatenate([dK[:, :3], 0 * dK[:, 3:]], axis=1)[:, None, :] / 3.0)"))
    errors = {nz: c.layered(nz, engine=engine)[2] for nz in (20, 40, 80)}
    o = math.log2(errors[40] / errors[80])
    report(record_property, "i3", {"errors": errors, "order_40_80": o, "value_factor": errors[80] / 1e-4})
    assert o < 1.9 and errors[80] > 1e-4


def test_i4_face_areas_doubled_fail_ex2(record_property):
    engine = c.injected(("area[:, None] * _FACE_WEIGHTS[None, :]", "2.0 * area[:, None] * _FACE_WEIGHTS[None, :]"))
    _, r = c.unit_gradient(-1.0, engine=engine)
    error = float(np.max(np.abs(np.asarray(r.pressure_head) - math.log(0.5))))
    report(record_property, "i4", {"ex2_error_m": error, "factor": error / 1e-10})
    assert error / 1e-10 >= 1e6


def test_i5_normals_reversed_fail_ex2(record_property):
    engine = c.injected(("normal[inward] *= -1.0", "normal[~inward] *= -1.0"))
    with pytest.raises(ValueError, match="facing against gravity") as error:
        c.unit_gradient(-1.0, engine=engine)
    report(record_property, "i5", str(error.value))


def test_i6_lumped_mass_of_a_third_fails_layw(record_property):
    engine = c.injected(("return float(np.sum(self.vol[:, None] / 4.0 * W))",
                         "return float(np.sum(self.vol[:, None] / 3.0 * W))"),
                        ("local = self.vol[:, None] / 4.0 * diff", "local = self.vol[:, None] / 3.0 * diff"))
    mesh, r, _, area = c.layered(80, engine=engine)
    exact = area * rr.layered_steady_water(c.LAY_LAYERS, c.LAY_FLUX, method="quadrature")
    defect = abs(r.stored_water / exact - 1)
    report(record_property, "i6", {"layw": defect, "factor": defect / 1e-4})
    assert defect / 1e-4 >= 1e3


def test_i7_consistent_mass_fails_mon_on_cel(record_property):
    mesh, r, area = c.celia(mass="consistent")
    h = np.asarray(r.pressure_head)
    worst = max(float(-10.0 - h.min()), float(h.max() + 0.75))
    report(record_property, "i7", {"undershoot_m": float(-10.0 - h.min()), "overshoot_m": float(h.max() + 0.75),
                                   "factor": worst / 1e-9})
    assert worst / 1e-9 >= 1e6


def test_i8_seepage_face_held_at_zero_fails_sp1_b(record_property):
    """The base held at h = 0 without switching, over the first 2 units of SP1 (the fault acts from step 1)."""
    mesh, r, area = c.lysimeter(end_units=2, prescribed_base=True)
    nodes = np.unique(mesh.tagged_faces["z0"])
    active = np.ones((len(r.time), len(nodes)), dtype=bool)
    active[0] = False
    m = sp1_measures(mesh, r, area, nodes=nodes, active=active)
    first = float(r.outward_flow_rate["z0"][1])
    report(record_property, "i8", {"b": m["b"], "factor": m["b_worst_over_bound"],
                                   "first_step_inflow_over_top_flux": -first / (0.5e-5 * area)})
    assert not m["b"] and m["b_worst_over_bound"] >= 1e6


def test_i10_y_gradients_dropped_fail_sat1(record_property):
    engine = c.injected(("        self.grad, self.vol = _tet_gradients(self.nodes, self.tets)",
                         "        self.grad, self.vol = _tet_gradients(self.nodes, self.tets)\n"
                         "        self.grad = self.grad * np.array([1.0, 0.0, 1.0])"))
    mesh, r = c.saturated_steady(engine=engine)
    d = solve_steady_heat_3d(mesh, thermal_conductivity=dict(c.SAT_KS), prescribed_temperature=c.sat_held(mesh))
    H = np.asarray(r.pressure_head) + mesh.nodes[:, 2]
    head = float(np.max(np.abs(H - d.temperature))) / float(np.ptp(d.temperature))
    report(record_property, "i10", {"sat1_head_over_span": head, "factor": head / 1e-10})
    assert head / 1e-10 >= 1e6


def test_i11_one_soil_per_interface_node_fails_layw(record_property):
    engine = c.injected(("        if self.ss is not None:\n            sat = H > 0\n",
                         "        first = np.full(self.N, -1)\n"
                         "        first[self.tets[::-1].ravel()] = np.repeat(self.soil_index[::-1], 4)\n"
                         "        Wn = np.empty(self.N)\n"
                         "        for k, s in enumerate(self.soils):\n"
                         "            Wn[first == k] = _r2.theta(s, h[first == k])\n"
                         "        W = Wn[self.tets]\n"
                         "        if self.ss is not None:\n            sat = H > 0\n"))
    mesh, r, _, area = c.layered(80, engine=engine)
    exact = area * rr.layered_steady_water(c.LAY_LAYERS, c.LAY_FLUX, method="quadrature")
    defect = abs(r.stored_water / exact - 1)
    report(record_property, "i11", {"layw": defect, "factor": defect / 1e-4})
    assert defect / 1e-4 >= 10
