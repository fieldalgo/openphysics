# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.steady3d`` with ``convection``, against closed-form 1D answers.

Registered on 2026-12-07, before any result was seen (HQ ``work/openphysics-thermal-steady3d-convection.md``).
The plate is 10 x 10 x 1 mm; z0 and z1 are planes and the sides are insulated, so the problem is 1D in z
(in x for C5).

- C1: one layer k = 2 W/(m K), z0 at 300 K, convection on z1 with h = 5000 W/(m^2 K) and 350 K, no source:
  T = T0 + (Ta - T0) h z / (k + h L). P1 holds a linear field exactly: every node to 1e-10 of Ta - T0;
  the convective heat rate against h A (T_s - Ta) and against the z0 reaction, both to a relative 1e-10.
- C2: two layers (0.2 mm k = 2 under 0.8 mm k = 150), as C1: piecewise linear, nodes to 1e-10.
- C3: convection on both faces (z0: h = 1000, 300 K; z1: h = 5000, 350 K), no fixed temperature: the
  series-resistance answer, nodes to 1e-10 of the ambient difference.
- C4: a source of 1e9 W/m^3 with C1's faces, on a 1 x 1 mm footprint (the registered 10 x 10 mm one is
  over the 600,000-tetrahedron limit at 0.0625 mm; a deviation found when running, reported): T = T0 + a z - q z^2 / (2k),
  a = (q L + h q L^2 / (2k) - h (T0 - Ta)) / (k + h L). The heat balance to 1e-10 on every mesh; the
  nodal error at element sizes 0.25, 0.125 and 0.0625 mm: when the finest exceeds 1e-10 of the rise, the
  observed order between neighbours must be at least 1.8 and the finest error at most 1e-3 of the rise;
  otherwise (nodal superconvergence of a 1D field) 1e-10 is the criterion.
- C5: C1 along x on the meshloom route (one box, x0 fixed, convection on x1), nodes to 1e-10.

The refusals, the anchoring of a separate body by a positive convection, and a result without
convection keeping thermal.steady3d-result-v2 are checked below.
"""

import copy

import numpy as np
import pytest

from simcase import Document, DocumentError, run

L, K, H, T0, TA = 1e-3, 2.0, 5000.0, 300.0, 350.0
AREA = 1e-4


def conv(h, t):
    return {"heat_transfer_coefficient": f"{h} W/(m^2 K)", "ambient_temperature": f"{t} K"}


def plate(physics, layers=(("plate", 1.0, K),), h="0.25 mm", side=10):
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": side, "ymin": 0, "ymax": side, "zmin": 0,
                       "zmax": sum(t for _, t, _ in layers)},
            "background": {"material": None},
            "features": [{"name": "stack", "type": "layers", "z0": 0,
                          "layers": [{"name": n, "thickness": t, "material": n} for n, t, _ in layers]}]}
    return {"openphysics": "0.3", "name": "convection plate", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {n: {"thermal_conductivity": f"{k} W/(m K)"} for n, _, k in layers},
            "physics": {"h": {"type": "thermal.steady3d", **physics}}, "mesh": {"element_size": h}}


def box(physics, boxes=None, h="1 mm"):
    boxes = boxes or {"b": (0, 10, 0, 1, 0, 1)}
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    lo = np.min([b[0::2] for b in boxes.values()], axis=0)
    hi = np.max([b[1::2] for b in boxes.values()], axis=0)
    comp = {"dimension": "3d", "length_unit": "mm", "domain": dict(zip(keys, (lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]))),
            "background": {"material": None},
            "features": [{"name": n, "type": "box", **dict(zip(keys, map(float, b))), "material": "m"}
                         for n, b in boxes.items()]}
    return {"openphysics": "0.3", "name": "convection box", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"m": {"thermal_conductivity": f"{K} W/(m K)"}},
            "physics": {"h": {"type": "thermal.steady3d", **physics}}, "mesh": {"element_size": h}}


def solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def refusal(data, at_run=True):
    with pytest.raises(DocumentError) as err:
        if at_run:
            solve(data)
        else:
            Document.from_dict(copy.deepcopy(data)).validate()
    return err.value.code, err.value.path, str(err.value)


def nodal_error(result, exact, axis=2):
    return float(np.abs(result.temperature - exact(result.mesh.nodes[:, axis])).max())


ONE_FACE = {"prescribed_temperature": {"z0": f"{T0} K"}, "convection": {"z1": conv(H, TA)}}


def test_c1_one_layer_is_linear_and_its_heat_rates_agree():
    result = solve(plate(ONE_FACE))
    error = nodal_error(result, lambda z: T0 + (TA - T0) * H * z / (K + H * L)) / (TA - T0)
    s = result.summary()
    surface = T0 + (TA - T0) * H * L / (K + H * L)
    analytic = H * AREA * (surface - TA)                         # outward, negative: heat enters from the air
    convective = s["outward_convective_heat_rate"]["value"]
    reaction = s["outward_reaction_heat_rate"]["value"]
    print(f"C1: nodes {error:.3e}; convective {convective!r} W vs h A (Ts - Ta) {analytic!r} W; "
          f"reaction {reaction!r} W; balance {s['relative_conservation_residual']['value']:.3e}")
    assert result.result_format == "thermal.steady3d-result-v3"
    assert error <= 1e-10
    assert abs(convective - analytic) <= 1e-10 * abs(analytic)
    assert abs(convective + reaction) <= 1e-10 * abs(analytic)
    assert s["relative_conservation_residual"]["value"] <= 1e-10
    assert set(s["convection"]) == {"z1"}
    assert result.arrays()["outward_convective_heat_rate"].shape == (result.mesh.num_nodes,)


def test_c2_two_layers_are_piecewise_linear():
    k1, t1, k2, t2 = 2.0, 0.2e-3, 150.0, 0.8e-3
    flux = (TA - T0) / (t1 / k1 + t2 / k2 + 1 / H)              # into the plate at z1, out at z0

    def exact(z):
        return np.where(z <= t1, T0 + flux * z / k1, T0 + flux * t1 / k1 + flux * (z - t1) / k2)
    result = solve(plate(ONE_FACE, layers=(("low", 0.2, k1), ("high", 0.8, k2))))
    error = nodal_error(result, exact) / (TA - T0)
    print(f"C2: nodes {error:.3e}")
    assert error <= 1e-10


def test_c3_convection_on_both_faces_holds_the_plate_without_a_fixed_temperature():
    h1, t1, h2, t2 = 1000.0, 300.0, 5000.0, 350.0
    flux = (t2 - t1) / (1 / h1 + L / K + 1 / h2)
    result = solve(plate({"convection": {"z0": conv(h1, t1), "z1": conv(h2, t2)}}))
    error = nodal_error(result, lambda z: t1 + flux / h1 + flux * z / K) / (t2 - t1)
    print(f"C3: nodes {error:.3e}")
    assert error <= 1e-10
    assert result.summary()["relative_conservation_residual"]["value"] <= 1e-10


def test_c4_a_source_against_the_quadratic_answer():
    q = 1e9
    a = (q * L + H * q * L ** 2 / (2 * K) - H * (T0 - TA)) / (K + H * L)

    def exact(z):
        return T0 + a * z - q * z ** 2 / (2 * K)
    rise = float(np.ptp(exact(np.linspace(0, L, 1001))))
    errors = []
    for size in ("0.25 mm", "0.125 mm", "0.0625 mm"):
        # a 1 x 1 mm footprint: at 0.0625 mm the registered 10 x 10 mm one needs about 2.6 million tetrahedra,
        # over the 600,000 limit; the answer is 1D in z, so the footprint's width does not enter it
        result = solve(plate({**ONE_FACE, "heat_source_density": f"{q} W/m^3"}, h=size, side=1))
        balance = result.summary()["relative_conservation_residual"]["value"]
        errors.append(nodal_error(result, exact) / rise)
        print(f"C4 h={size}: nodes {errors[-1]:.3e} of the rise {rise:.4g} K; balance {balance:.3e}")
        assert balance <= 1e-10
    if errors[-1] > 1e-10:
        orders = [np.log2(errors[i] / errors[i + 1]) for i in range(2)]
        print(f"C4 observed orders {orders}")
        assert min(orders) >= 1.8 and errors[-1] <= 1e-3
    else:
        assert errors[-1] <= 1e-10


def test_c5_the_meshloom_route_along_x():
    result = solve(box({"prescribed_temperature": {"x0": f"{T0} K"}, "convection": {"x1": conv(H, TA)}}))
    assert result.route == "meshloom"
    length = 10e-3
    error = nodal_error(result, lambda x: T0 + (TA - T0) * H * x / (K + H * length), axis=0) / (TA - T0)
    print(f"C5: nodes {error:.3e}")
    assert error <= 1e-10


# ----------------------------------------------------------------------------- refusals and anchoring

def test_no_fixed_temperature_and_no_positive_convection_is_refused():
    code, path, words = refusal(plate({"convection": {"z1": conv(0, TA)}}), at_run=False)
    assert (code, path) == ("E-KEY-MISSING", "physics.h.prescribed_temperature")
    assert "or a convection with a positive heat_transfer_coefficient" in words


def test_a_convection_on_a_fixed_temperature_name_is_refused():
    data = plate({"prescribed_temperature": {"z0": "300 K", "z1": "310 K"}, "convection": {"z1": conv(H, TA)}})
    assert refusal(data, at_run=False) == (
        "E-CONTRACT", "physics.h.convection.z1",
        "physics.h.convection.z1: z1 has a fixed temperature; a convection cannot act on a fully "
        "prescribed-temperature face")


def test_an_unknown_convection_name_is_refused_as_a_fixed_temperature_name_is():
    code, path, _words = refusal(plate({**ONE_FACE, "convection": {"x9": conv(H, TA)}}), at_run=False)
    assert (code, path) == ("E-SELECTION-UNKNOWN", "physics.h.convection.x9")


def test_a_convection_without_its_ambient_is_refused():
    data = plate({"prescribed_temperature": {"z0": "300 K"},
                  "convection": {"z1": {"heat_transfer_coefficient": "10 W/(m^2 K)"}}})
    code, path, _words = refusal(data, at_run=False)
    assert code == "E-KEY-MISSING" and path.startswith("physics.h.convection.z1")


def test_a_convection_on_faces_a_fixed_name_holds_is_refused_on_the_mesh():
    # the box fills the domain: its face b.x1 is the domain's x1
    data = box({"prescribed_temperature": {"x0": "300 K", "x1": "310 K"}, "convection": {"b.x1": conv(H, TA)}})
    code, path, words = refusal(data)
    print(f"overlap: {code} {path} {words}")
    assert (code, path) == ("E-CONTRACT", "physics.h.convection.b.x1")
    assert "holds at a fixed temperature" in words


def test_heat_flux_is_still_not_taken():
    code, path, words = refusal(plate({**ONE_FACE, "inward_heat_flux": {"z1": "1 W/m^2"}}), at_run=False)
    assert (code, path) == ("E-KEY-UNKNOWN", "physics.h.inward_heat_flux")


TWO = {"a": (0, 1, 0, 1, 0, 1), "b": (0, 1, 0, 1, 1.5, 2)}


@pytest.mark.parametrize("h, refused", [(25.0, False), (0.0, True)])
def test_a_separate_body_is_held_by_a_positive_convection_only(h, refused):
    data = box({"prescribed_temperature": {"z0": "300 K"}, "convection": {"b.z1": conv(h, 290)}}, boxes=TWO,
               h="0.25 mm")
    if refused:
        code, path, words = refusal(data)
        assert (code, path) == ("E-CONTRACT", "physics.h.prescribed_temperature")
        assert words.startswith("physics.h.prescribed_temperature: b is a separate body")
    else:
        result = solve(data)
        on_b = result.mesh.nodes[:, 2] > 1.25e-3
        # b alone with one convective face and no source sits at the ambient
        assert np.abs(result.temperature[on_b] - 290.0).max() <= 1e-10 * 290.0


def test_a_result_without_convection_keeps_v2_and_its_keys():
    result = solve(plate({"prescribed_temperature": {"z0": "300 K"}, "heat_source_density": "1e6 W/m^3"}))
    s = result.summary()
    assert result.result_format == s["result_format"] == "thermal.steady3d-result-v2"
    assert "convection" not in s and "outward_convective_heat_rate" not in s
    assert "outward_convective_heat_rate" not in result.arrays()
