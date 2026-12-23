# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""flow.two_phase2d stages B (wall wetting) and C (Marangoni flow): the document side, before any solve.

The stages are closed until the engine has the options and their gates are judged; these tests check the helpers
the kind will call (reading, refusals, where the contour may meet a boundary, the temperature field, the surface
tension range and bound, the contact-line summary) and the injections the registration names for them.
"""

import math

import numpy as np
import pytest
from simcase import Document, DocumentError
from simcase import _two_phase2d_stages as st
from simcase import two_phase2d as tp

from test_two_phase2d import document


@pytest.fixture(scope="module")
def prep():
    doc = Document.from_dict(document())
    doc.validate()
    return tp.prepare(doc)


def refusal(call, *args):
    with pytest.raises(DocumentError) as error:
        call(*args)
    return error.value.code, error.value.path


def test_the_stages_are_closed():
    assert st.OPEN_STAGES == frozenset()


def test_the_engine_options_must_be_written():
    good = {"surface_tension_force": "balanced", "redistancing": "p2_closest"}
    st.check_options(good, "physics.tp", "wall wetting")
    assert refusal(st.check_options, {"redistancing": "p2_closest"}, "physics.tp", "x") == \
        ("E-CONTRACT", "physics.tp.surface_tension_force")
    assert refusal(st.check_options, {**good, "redistancing": "geometric"}, "physics.tp", "x") == \
        ("E-CONTRACT", "physics.tp.redistancing")


# ----------------------------------------------------------------------------- stage B: wall_wetting

def wet(table, owners=None):
    return st.wall_wetting({"wall_wetting": table}, "physics.tp", owners or {})


def test_wall_wetting_maps_to_the_engine_arguments():
    w = wet({"bottom": {"contact_angle": math.radians(60), "slip_length": 0.05, "wall_velocity": 0.0},
             "top": {"slip_length": 0.02}})
    assert w.walls == ("bottom", "top")
    assert w.contact_angle == {"bottom": math.pi / 3}                       # "60 deg" is bitwise pi/3
    assert w.navier_slip == {"bottom": 0.05, "top": 0.02}
    assert w.wall_velocity == {"bottom": 0.0}
    assert w.engine_arguments() == {"navier_slip": {"bottom": 0.05, "top": 0.02}, "wall_velocity": {"bottom": 0.0},
                                    "contact_angle": {"bottom": math.pi / 3}}
    assert wet({"top": {"contact_angle": 1.0}}).engine_arguments()["navier_slip"] is None


@pytest.mark.parametrize("table, owners, expected", [
    ({}, {}, ("E-CONTRACT", "physics.tp.wall_wetting")),
    ({"bottom": {}}, {}, ("E-CONTRACT", "physics.tp.wall_wetting.bottom")),
    ({"bottom": {"contact_angle": 1.0}}, {"bottom": "slip"}, ("E-CONTRACT", "physics.tp.wall_wetting.bottom")),
    ({"bottom": {"contact_angle": 0.0}}, {}, ("E-DOMAIN", "physics.tp.wall_wetting.bottom.contact_angle")),
    ({"bottom": {"contact_angle": math.pi}}, {}, ("E-DOMAIN", "physics.tp.wall_wetting.bottom.contact_angle")),
    ({"bottom": {"slip_length": 0.0}}, {}, ("E-DOMAIN", "physics.tp.wall_wetting.bottom.slip_length")),
    ({"bottom": {"wall_velocity": 1.0}}, {}, ("E-CONTRACT", "physics.tp.wall_wetting.bottom.wall_velocity")),
    ({"bottom": {"contact_angle": True}}, {}, ("E-VALUE-FORM", "physics.tp.wall_wetting.bottom.contact_angle")),
])
def test_wall_wetting_refusals(table, owners, expected):
    assert refusal(wet, table, owners) == expected


def test_a_bare_degree_value_gets_a_hint():
    with pytest.raises(DocumentError, match="looks like degrees"):
        wet({"bottom": {"contact_angle": 60.0}})


def test_injection_n_degrees_below_pi_are_not_caught_here():
    # 2 (meant as 2 deg) is a valid 2 rad: only the identity against the engine call (W1) sees the missing
    # conversion, which is why W1 has a 2 deg case
    assert wet({"bottom": {"contact_angle": 2.0}}).contact_angle == {"bottom": 2.0}
    assert math.radians(2.0) != 2.0


def test_injection_u_each_wall_keeps_its_own_slip_length():
    w = wet({"bottom": {"slip_length": 0.05}, "top": {"slip_length": 0.02}})
    assert w.navier_slip["bottom"] != w.navier_slip["top"]


# ----------------------------------------------------------------------------- where the contour meets a boundary

def test_the_contour_meets_a_wall_only_when_it_crosses_it(prep):
    xy = prep.dofs.coords
    bottom = prep.mesh.boundary_edges["bottom"]
    inside = tp.circle_level_set(xy, (0.5, 0.5), 0.25)
    cap = tp.circle_level_set(xy, (0.5, 0.0), 0.25)                      # a cap on the bottom wall
    layer = xy[:, 1] - 0.5                                               # the lower half inside
    assert not st.contour_meets(prep.dofs, bottom, inside)
    assert st.contour_meets(prep.dofs, bottom, cap)
    assert not st.contour_meets(prep.dofs, bottom, layer)                # wholly in the inside phase
    assert st.contour_meets(prep.dofs, prep.mesh.boundary_edges["left"], layer)
    assert not st.contour_meets(prep.dofs, np.zeros((0, 2), int), cap)


@pytest.mark.parametrize("condition", ["contact_angle", "symmetry", "prescribed_velocity", "traction_free"])
def test_allowed_meetings(condition):
    st.check_meetings({"bottom": True, "top": False}, {"bottom": condition, "top": "no_slip"}, "physics.tp.x")


@pytest.mark.parametrize("condition, words", [("slip", "symmetry"), ("wall_wetting", "contact_angle"),
                                              ("no_slip", "pinned")])
def test_refused_meetings(condition, words):
    # injection (s): a contact line on a no-slip wall is refused
    with pytest.raises(DocumentError, match=words) as error:
        st.check_meetings({"bottom": True}, {"bottom": condition}, "physics.tp.initial_interface")
    assert (error.value.code, error.value.path) == ("E-CONTRACT", "physics.tp.initial_interface")


def test_a_boundary_wholly_in_one_phase_needs_no_rule():
    st.check_meetings({"bottom": False}, {"bottom": "no_slip"}, "physics.tp.x")


def test_tangent_axis(prep):
    nodes = prep.mesh.nodes
    assert st.tangent_axis(nodes, prep.mesh.boundary_edges["bottom"]) == 0
    assert st.tangent_axis(nodes, prep.mesh.boundary_edges["left"]) == 1


# ----------------------------------------------------------------------------- contact-line summary

def test_the_contact_history():
    lines = ({"bottom": (((0.7, 0.0), 1.6), ((0.3, 0.0), 1.5))},
             {"bottom": (((0.72, 0.0), 1.2), ((0.28, 0.0), 1.1))},
             {"bottom": (((0.75, 0.0), 1.05),)})
    theta_e = math.pi / 3
    h = st.contact_history(lines, [0, 1, 2], {"bottom": theta_e}, {"bottom": 0})
    assert h.points["bottom"][0] == [(0.3, 0.0), (0.7, 0.0)]                  # ordered along the tangent
    assert h.counts["bottom"] == [2, 2, 1]
    assert h.angles["bottom"][1] == [1.1, 1.2]
    assert h.errors["bottom"][1] == [1.1 - theta_e, 1.2 - theta_e]
    assert h.spread["bottom"][:2] == [pytest.approx(0.2), pytest.approx(0.22)] and h.spread["bottom"][2] is None
    assert h.largest_final_error() == {"bottom": (abs(1.05 - theta_e), 1.05 - theta_e)}
    assert st.contact_changes(h.counts["bottom"], [0.0, 0.1, 0.2]) == [(2, 0.2, 2, 1)]
    empty = st.contact_history(({},), [0], {"top": 1.0}, {"top": 0})
    assert empty.counts["top"] == [0] and empty.largest_final_error() == {"top": (None, None)}


def test_the_start_angle_note_at_5_degrees():
    theta_e = math.pi / 3
    assert st.start_angle_note(theta_e + st.START_ANGLE + 1e-9, theta_e)
    assert not st.start_angle_note(theta_e + st.START_ANGLE - 1e-9, theta_e)


# ----------------------------------------------------------------------------- stage C: Marangoni

def marangoni_entry(**change):
    e = {"surface_tension": {"value": 0.01, "temperature_derivative": 1e-3, "reference_temperature": 300.0},
         "temperature": {"uniform_gradient": {"point": [0.25, 0.5], "value": 300.0, "gradient": [1.0, 0.0]}}}
    e.update(change)
    return e


def test_a_number_is_a_constant_surface_tension():
    assert st.marangoni({"surface_tension": 1.0}, "physics.tp") is None


def test_the_marangoni_arguments_and_the_temperature_bitwise():
    m = st.marangoni(marangoni_entry(), "physics.tp")
    args = m.engine_arguments()
    assert (args["surface_tension"], args["surface_tension_temperature_derivative"],
            args["reference_temperature"]) == (0.01, 1e-3, 300.0)
    rng = np.random.default_rng(3)
    x, y = rng.uniform(0, 3, 50), rng.uniform(0, 1, 50)
    hand = 300.0 + (1.0 * (x - 0.25) + 0.0 * (y - 0.5))                 # M1's hand-written callback
    assert np.array_equal(args["temperature"](x, y, 0.7), hand)
    # injection (q): the gradient applied from the origin is not the same field
    assert not np.array_equal(300.0 + (1.0 * x + 0.0 * y), hand)
    # injection (o): sigma_T's sign shows in sigma(T)
    flipped = st.marangoni(marangoni_entry(surface_tension={"value": 0.01, "temperature_derivative": -1e-3,
                                                            "reference_temperature": 300.0}), "physics.tp")
    nodes = np.array([[1.25, 0.5]])
    assert m.sigma_at(nodes)[0] > 0.01 > flipped.sigma_at(nodes)[0]


@pytest.mark.parametrize("change, expected", [
    ({"surface_tension": {"value": 0.01, "temperature_derivative": 1e-3}},
     ("E-KEY-MISSING", "physics.tp.surface_tension.reference_temperature")),
    ({"temperature": None}, ("E-KEY-MISSING", "physics.tp.temperature")),
    ({"surface_tension": 0.01}, ("E-KEY-MISSING", "physics.tp.surface_tension.temperature_derivative")),
    ({"surface_tension": {"value": -0.01, "temperature_derivative": 1e-3, "reference_temperature": 300.0}},
     ("E-DOMAIN", "physics.tp.surface_tension.value")),
    ({"surface_tension": {"value": 0.01, "temperature_derivative": 1e-3, "reference_temperature": 0.0}},
     ("E-TEMPERATURE-NONPOSITIVE", "physics.tp.surface_tension.reference_temperature")),
    ({"temperature": {"time_table": {}}}, ("E-CONTRACT", "physics.tp.temperature.time_table")),
    ({"temperature": {"result": "a.npz"}}, ("E-CONTRACT", "physics.tp.temperature.result")),
    ({"temperature": {"two_layer_cosine": {}}}, ("E-CONTRACT", "physics.tp.temperature.two_layer_cosine")),
    ({"temperature": {"coupled": {}}}, ("E-CONTRACT", "physics.tp.temperature.coupled")),
    ({"temperature": {"radial": {}}}, ("E-CONTRACT", "physics.tp.temperature.radial")),
    ({"temperature": {"uniform_gradient": {"point": [0, 0], "value": 300.0}}},
     ("E-KEY-MISSING", "physics.tp.temperature.uniform_gradient.gradient")),
    ({"temperature": {"uniform_gradient": {"point": [0], "value": 300.0, "gradient": [1, 0]}}},
     ("E-VALUE-FORM", "physics.tp.temperature.uniform_gradient")),
    ({"temperature": {"uniform_gradient": {"point": [0, 0], "value": -1.0, "gradient": [1, 0]}}},
     ("E-TEMPERATURE-NONPOSITIVE", "physics.tp.temperature.uniform_gradient.value")),
])
def test_marangoni_refusals(change, expected):
    assert refusal(st.marangoni, marangoni_entry(**change), "physics.tp") == expected


def test_sigma_positive_at_every_vertex():
    nodes = np.array([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]])          # sigma = 0 at x = 2 only
    entry = {"value": 0.01, "temperature_derivative": -5e-3, "reference_temperature": 300.0}
    tg = {"uniform_gradient": {"point": [0.0, 0.0], "value": 300.0, "gradient": [1.0, 0.0]}}
    m = st.marangoni({"surface_tension": entry, "temperature": tg}, "physics.tp")
    with pytest.raises(DocumentError, match=r"at the mesh vertex \(2, 0\)") as error:   # exactly zero at x = 2
        st.surface_tension_range(m, nodes, "physics.tp")
    assert (error.value.code, error.value.path) == ("E-DOMAIN", "physics.tp.surface_tension")
    found = st.surface_tension_range(m, nodes[:2] + [1.0 - 1e-9, 0.0], "physics.tp")    # just positive
    assert found.smallest > 0 and found.at_smallest[0] == pytest.approx(2.0 - 1e-9)


def test_the_range_warning_at_half_sigma0():
    entry = {"value": 0.01, "temperature_derivative": -1e-3, "reference_temperature": 300.0}
    tg = {"uniform_gradient": {"point": [0.0, 0.0], "value": 300.0, "gradient": [1.0, 0.0]}}
    m = st.marangoni({"surface_tension": entry, "temperature": tg}, "physics.tp")
    low = st.surface_tension_range(m, np.array([[0.0, 0.0], [5.0 + 1e-9, 0.0]]), "physics.tp")
    high = st.surface_tension_range(m, np.array([[0.0, 0.0], [5.0 - 1e-9, 0.0]]), "physics.tp")
    assert st.surface_tension_low(m, low) and not st.surface_tension_low(m, high)


def test_the_bound_uses_the_largest_vertex_sigma():
    entry = {"value": 1.0, "temperature_derivative": 0.5, "reference_temperature": 300.0}
    tg = {"uniform_gradient": {"point": [0.0, 0.0], "value": 300.0, "gradient": [1.0, 0.0]}}
    m = st.marangoni({"surface_tension": entry, "temperature": tg}, "physics.tp")
    found = st.surface_tension_range(m, np.array([[0.0, 0.0], [2.0, 0.0]]), "physics.tp")
    assert found.largest == 2.0
    bound = st.marangoni_bound(1.0, 1.0, 0.05, found)
    assert bound == tp.capillary_bound(1.0, 1.0, 0.05, 2.0)
    # injection (r): the bound from sigma0 is larger, so a step between the two would pass unseen
    assert tp.capillary_bound(1.0, 1.0, 0.05, 1.0) > bound
