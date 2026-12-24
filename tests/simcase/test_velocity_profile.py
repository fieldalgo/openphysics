# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A velocity profile in ``prescribed_velocity`` of the 2D flow documents (``simcase.velocity_profile``).

Criteria registered before the code (2026-12-23), with one amendment before it:

- V1, V2: planar and pipe Poiseuille flow is exact on every mesh: velocity within 1e-9 of the largest speed, pressure
  gradient within 1e-8. V3: the annulus converges at order 2.7 or more in L2.
- V4: the requested flow rate is the exact one within 1e-12, the solved one within 1e-9 of it. V5: tables.
- V6: a mean with a time table carries V(t) H at every time; held constant it ends in the steady answer (1e-6).
- V7: FSI1 (Turek and Hron) as a document (slow). V8: units and similarity.
- V10: the order of inlet and walls changes no bit. V11: the other kinds solve the flow of ``flow.navier_stokes2d``.
- V12, V16: refusals, each with its code and path. V17: a species inlet beside a wall of another concentration.
"""

import copy
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402

REST = ["0 m/s", "0 m/s"]
LENGTH, HEIGHT, MEAN, RHO = 1.0, 0.5, 0.2, 1.0
MU = RHO * MEAN * 2 * HEIGHT / 100.0                                     # Re = 100 on 2 H
OPEN = {"right": ["0 Pa", "0 Pa"]}                       # the outlet a conjugate document names


def developed(*mean):
    return {"profile": "fully_developed", "mean_velocity": list(mean)}


IN = developed(f"{MEAN} m/s", "0 m/s")


def document(kind="flow.navier_stokes2d", velocity=None, size=0.1, dimension="2d", domain=(0, LENGTH, 0, HEIGHT), features=(),
             refined=None):
    component = {"dimension": dimension, "length_unit": "m", "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), domain)),
                 "background": {"material": "fluid"}, "features": list(features)}
    if dimension == "2d":
        component["depth"] = None
    velocity = {"bottom": REST, "top": REST, "left": IN, "right": IN} if velocity is None else velocity
    data = {"openphysics": "0.3", "name": "profile", "geometry": {"version": 1, "components": {"channel": component}},
            "materials": {"fluid": {"mass_density": f"{RHO} kg/m^3", "dynamic_viscosity": f"{MU!r} Pa s"}},
            "physics": {"flow": {"type": kind, "prescribed_velocity": velocity}}, "mesh": {"element_size": f"{size} m"}}
    if refined:
        name, value = refined
        data["mesh"]["controls"] = [{"select": name, "element_size": f"{value} m"}]
    return data


def solved(data):
    return run(Document.from_dict(data), verbose=False)


def points(result):
    x, e = result.node_coordinates, np.asarray(result.edges)
    return np.concatenate([x, 0.5 * (x[e[:, 0]] + x[e[:, 1]])])


def gradient(result, axis):
    """The slope of the pressure along the channel, by least squares over the nodes."""
    return float(np.polyfit(result.node_coordinates[:, axis], result.pressure, 1)[0])


# ----------------------------------------------------------------------------- V1 to V3: exact flows

#: a patch of the same fluid, meshed finer: an uneven mesh whose nodes lie anywhere on the inlet
PATCH = {"name": "patch", "type": "rect", "x": 0, "y": 0.1, "w": 0.3, "h": 0.17, "material": "fluid"}


@pytest.mark.parametrize("kind", ["flow.stokes2d", "flow.navier_stokes2d"])
@pytest.mark.parametrize("uneven", [False, True])
def test_v1_planar_poiseuille_is_exact(kind, uneven):
    data = document(kind, features=[PATCH] if uneven else [], refined=("patch", 0.03) if uneven else None)
    if kind == "flow.stokes2d":
        del data["materials"]["fluid"]["mass_density"]
    r = solved(data)
    s = points(r)[:, 1] / HEIGHT
    exact = np.stack([6 * MEAN * s * (1 - s), 0 * s], 1)
    assert np.max(np.abs(r.velocity - exact)) <= 1e-9 * 1.5 * MEAN
    assert gradient(r, 0) == pytest.approx(-12 * MU * MEAN / HEIGHT**2, rel=1e-8)
    flow = r.prescribed_flow()
    for name, sign in (("left", -1), ("right", 1)):
        assert flow[name]["requested"] == pytest.approx(sign * MEAN * HEIGHT, rel=1e-12)
        assert flow[name]["actual"] == pytest.approx(sign * MEAN * HEIGHT, rel=1e-9)
        assert flow[name]["corrected_points"] == flow[name]["uncorrected_points"] == 0


UP = developed("0 m/s", f"{MEAN} m/s")


@pytest.mark.parametrize("size", [0.12, 0.06])
def test_v2_pipe_poiseuille_is_exact(size):
    r = solved(document(velocity={"right": REST, "bottom": UP, "top": UP}, size=size, dimension="axisymmetric",
                        domain=(0, HEIGHT, 0, LENGTH)))
    x = points(r)[:, 0]
    exact = np.stack([0 * x, 2 * MEAN * (1 - (x / HEIGHT) ** 2)], 1)
    assert np.max(np.abs(r.velocity - exact)) <= 1e-9 * 2 * MEAN
    assert gradient(r, 1) == pytest.approx(-8 * MU * MEAN / HEIGHT**2, rel=1e-8)
    flow = r.prescribed_flow()["bottom"]
    assert flow["requested"] == pytest.approx(-MEAN * math.pi * HEIGHT**2, rel=1e-12)
    assert flow["actual"] == pytest.approx(flow["requested"], rel=1e-9)
    assert r.duct_flow()["shape"] == "pipe"


def test_v3_the_annulus_converges():
    inner, outer = 0.5, 1.0
    k = inner / outer
    scale = MEAN / (0.5 * (1 + k**2 - (1 - k**2) / math.log(1 / k)))
    errors = []
    for size in (0.2, 0.1, 0.05):
        r = solved(document(velocity={"left": REST, "right": REST, "bottom": UP, "top": UP}, size=size,
                            dimension="axisymmetric", domain=(inner, outer, 0, LENGTH)))
        x = points(r)
        # the error at the centroids of the triangles, by the P2 shape functions, weighted by their area
        t, e = np.asarray(r.mesh.triangles), np.asarray(r.edges)
        index = {tuple(sorted(p)): len(r.node_coordinates) + i for i, p in enumerate(e.tolist())}
        mids = np.array([[index[tuple(sorted((q[i], q[j])))] for i, j in ((0, 1), (1, 2), (2, 0))] for q in t.tolist()])
        middle = (4 * r.velocity[mids].sum(1) - r.velocity[t].sum(1)) / 9
        c, p = x[t].mean(1)[:, 0], x[t]
        area = 0.5 * np.abs(np.cross(np.c_[p[:, 1] - p[:, 0], 0 * c], np.c_[p[:, 2] - p[:, 0], 0 * c])[:, 2])
        exact = scale * (1 - (c / outer) ** 2 + (1 - k**2) * np.log(c / outer) / math.log(1 / k))
        errors.append(math.sqrt(float(np.sum(area * ((middle[:, 1] - exact) ** 2 + middle[:, 0] ** 2)) / np.sum(area * exact**2))))
    orders = [math.log2(a / b) for a, b in zip(errors, errors[1:])]
    print("V3 errors", errors, "orders", orders)
    assert min(orders) >= 2.7 and errors[-1] <= 1e-4
    assert gradient(r, 1) == pytest.approx(-4 * MU * scale / outer**2, rel=1e-3)
    flow = r.prescribed_flow()["bottom"]
    assert flow["requested"] == pytest.approx(-MEAN * math.pi * (outer**2 - inner**2), rel=1e-12)
    assert flow["actual"] == pytest.approx(flow["requested"], rel=1e-4)


# ----------------------------------------------------------------------------- V5: tables

def table(rows):
    return {"profile": "table", "position": [[f"{x!r} m", f"{y!r} m"] for x, y, _u, _v in rows],
            "values": [[f"{u!r} m/s", f"{v!r} m/s"] for _x, _y, u, v in rows]}


def channel(inlet, **more):
    return document(velocity={"bottom": REST, "top": REST, "left": inlet}, **more)


def test_v5_a_table_carries_its_integral():
    base = solved(channel(IN))
    y = np.unique(base.node_coordinates[base.node_coordinates[:, 0] == 0.0, 1])
    u = np.where((y > 0) & (y < HEIGHT), 0.1 + 0.3 * y, 0.0)
    r = solved(channel(table([(0.0, float(a), float(b), 0.0) for a, b in zip(y, u)])))
    exact = float(np.sum(np.diff(y) * (u[1:] + u[:-1]) / 2))
    flow = r.prescribed_flow()["left"]
    assert flow["requested"] == pytest.approx(-exact, rel=1e-12)
    assert flow["actual"] == pytest.approx(-exact, rel=1e-9)


def test_v5_a_table_of_the_developed_flow_gives_its_answer_in_either_direction():
    base = solved(channel(IN))
    x = points(base)
    y = np.unique(x[x[:, 0] == 0.0, 1])
    rows = [(0.0, float(a), float(6 * MEAN * (a / HEIGHT) * (1 - a / HEIGHT)), 0.0) for a in y]
    up, down = solved(channel(table(rows))), solved(channel(table(rows[::-1])))
    assert np.max(np.abs(up.velocity - base.velocity)) <= 1e-12 * 1.5 * MEAN
    assert up.velocity.tobytes() == down.velocity.tobytes() and up.pressure.tobytes() == down.pressure.tobytes()


def test_v5_a_table_is_linear_between_its_points():
    """Added after the injection of a nearest-point reading passed (post hoc)."""
    r = solved(channel(table([(0.0, 0.0, 0.0, 0.0), (0.0, 0.2, 0.3, 0.0), (0.0, HEIGHT, 0.0, 0.0)])))
    x = points(r)
    inlet = x[:, 0] == 0.0
    exact = np.interp(x[inlet, 1], [0.0, 0.2, HEIGHT], [0.0, 0.3, 0.0])
    assert len(exact) > 5 and np.max(np.abs(r.velocity[inlet, 0] - exact)) <= 1e-12


def test_v5_a_table_on_a_pipe_is_weighted_with_the_radius():
    rows = [(0.0, 0.0, 0.0, 0.3), (0.2, 0.0, 0.0, 0.1), (0.5, 0.0, 0.0, 0.0)]
    r = solved(document(velocity={"right": REST, "bottom": table(rows)}, dimension="axisymmetric", domain=(0, HEIGHT, 0, LENGTH),
                        size=0.03))
    # 2 pi (int_0^0.2 (0.3 - r) r dr + int_0.2^0.5 (0.5 - r) r / 3 dr)
    exact = 2 * math.pi * ((0.15 * 0.2**2 - 0.2**3 / 3) + ((0.25 * 0.5**2 - 0.5**3 / 3) - (0.25 * 0.2**2 - 0.2**3 / 3)) / 3)
    assert r.prescribed_flow()["bottom"]["requested"] == pytest.approx(-exact, rel=1e-12)


# ----------------------------------------------------------------------------- V6: in time

def timed(means, step):
    times = [round(step * k, 10) for k in range(len(means))]
    data = channel({"profile": "fully_developed", "mean_velocity": {
        "x": {"waveform": "table", "time": {"unit": "s", "values": times}, "values": {"unit": "m/s", "values": means}},
        "y": "0 m/s"}})
    data["physics"]["flow"]["type"] = "flow.transient_navier_stokes2d"
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": times}}
    return data


def test_v6_a_mean_in_time_carries_its_flow():
    means = [0.0, 0.05, 0.2, 0.12, 0.03]
    r = solved(timed(means, 0.1))
    flow, asked = r.prescribed_flow["left"], -HEIGHT * np.array(means[1:])
    assert np.max(np.abs(flow["requested"] - asked)) <= 1e-12 * MEAN * HEIGHT
    assert np.max(np.abs(flow["actual"] - asked)) <= 1e-9 * MEAN * HEIGHT


def test_v6_held_constant_it_ends_in_the_steady_answer():
    r, steady = solved(timed([MEAN] * 41, 1.0)), solved(channel(IN))
    assert np.max(np.abs(r.velocity[-1] - steady.velocity)) <= 1e-6 * 1.5 * MEAN


# ----------------------------------------------------------------------------- V7: FSI1

def fsi1(h, bar, cylinder):
    return {"openphysics": "0.3", "name": "FSI1",
            "geometry": {"version": 1, "components": {"channel": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 2.5, "ymin": 0, "ymax": 0.41}, "background": {"material": "fluid"},
                "features": [{"name": "bar", "type": "rect", "x": 0.2, "y": 0.19, "w": 0.4, "h": 0.02, "material": "solid"},
                             {"name": "cylinder", "type": "circle", "cx": 0.2, "cy": 0.2, "r": 0.05, "material": None}]}}},
            "materials": {"fluid": {"mass_density": "1000 kg/m^3", "dynamic_viscosity": "1 Pa s"},
                          "solid": {"youngs_modulus": "1.4 MPa", "poisson_ratio": 0.4}},
            "physics": {"fsi": {"type": "fsi.steady2d", "solid_regions": ["bar"],
                                "prescribed_velocity": {"bottom": REST, "top": REST, "outer": REST,
                                                        "left": developed("0.2 m/s", "0 m/s")},
                                "prescribed_displacement": {"outer": ["0 m", "0 m"]},
                                "displacement_probes": {"A": ["0.6 m", "0.2 m"]},
                                "force_boundaries": {"body": ["outer", "interface"]}}},
            "mesh": {"element_size": f"{h} m", "controls": [{"select": "bar", "element_size": f"{bar} m"},
                                                            {"select": "cylinder", "near": f"{cylinder} m",
                                                             "far": f"{h} m", "refinement_distance": "0.01 m"}]},
            "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


@pytest.mark.slow
def test_v7_fsi1_as_a_document():
    """Turek, Hron, Razzaq, Wobker and Schäfer (2010), Table 2, on the 5,333-triangle mesh; and the engine called with the
    parabola by hand."""
    import galerkin.fsi as engine
    r = solved(fsi1(0.03, 0.01, 0.01))
    assert len(r.meshed.mesh.triangles) == 5333
    (ux, uy), (drag, lift) = r.probes["A"], r.forces["body"]
    errors = {"ux": ux / 2.2705e-5 - 1, "uy": uy / 8.2088e-4 - 1, "drag": drag / 14.2943 - 1, "lift": lift / 0.76375 - 1}
    print("V7", errors)
    for key, bound in (("ux", 0.05), ("uy", 0.03), ("drag", 0.01), ("lift", 0.05)):
        assert abs(errors[key]) <= bound, (key, errors[key])

    def parabola(x, y):
        return np.stack([1.5 * 0.2 * 4 * y * (0.41 - y) / 0.41**2 + 0 * x, 0 * x], -1)
    kwargs = {**r.solver_arguments, "prescribed_velocity": {**r.solver_arguments["prescribed_velocity"], "left": parabola}}
    direct = engine.solve_fsi_steady_2d(r.meshed.mesh, **kwargs)
    for mine, theirs in ((r.solved.flow.velocity, direct.flow.velocity), (r.solved.solid.displacement, direct.solid.displacement)):
        assert np.max(np.abs(mine - theirs)) <= 1e-12 * np.max(np.abs(theirs))


# ----------------------------------------------------------------------------- V8: units

def test_v8_other_units_give_the_same_bytes():
    data = channel(IN)
    other = copy.deepcopy(data)
    other["physics"]["flow"]["prescribed_velocity"]["left"] = developed(f"{MEAN * 1000:g} mm/s", "0 mm/s")
    a, b = solved(data), solved(other)
    assert a.velocity.tobytes() == b.velocity.tobytes() and a.pressure.tobytes() == b.pressure.tobytes()
    rows = [(0.0, 0.0, 0.0, 0.0), (0.0, 0.25, 0.25, 0.0), (0.0, 0.5, 0.0, 0.0)]
    first, second = channel(table(rows)), channel(table(rows))
    second["physics"]["flow"]["prescribed_velocity"]["left"] = {
        "profile": "table", "position": [["0 mm", "0 mm"], ["0 mm", "250 mm"], ["0 cm", "50 cm"]],
        "values": [["0 mm/s", "0 m/s"], ["250 mm/s", "0 m/s"], ["0 m/s", "0 m/s"]]}
    assert solved(first).velocity.tobytes() == solved(second).velocity.tobytes()


def test_v8_a_similar_channel_gives_the_same_numbers():
    """Lengths times 1/4 and speeds times 4 at one viscosity: the same Reynolds number."""
    small = channel(developed(f"{4 * MEAN} m/s", "0 m/s"), domain=(0, LENGTH / 4, 0, HEIGHT / 4), size=0.1 / 4)
    a, b = solved(channel(IN)), solved(small)
    assert np.max(np.abs(b.velocity / 4 - a.velocity)) <= 1e-12 * 1.5 * MEAN
    assert np.max(np.abs(b.pressure / 16 - a.pressure)) <= 1e-12 * np.max(np.abs(a.pressure))


# ----------------------------------------------------------------------------- V10, V11, V17: beside other conditions

def test_v10_the_order_of_inlet_and_walls_changes_nothing():
    first = document(velocity={"left": IN, "bottom": REST, "top": REST})
    a, b = solved(channel(IN)), solved(first)
    assert a.velocity.tobytes() == b.velocity.tobytes() and a.pressure.tobytes() == b.pressure.tobytes()


THERMAL = {"thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "1000 J/(m^3 K)"}


def species(order=("left", "bottom"), wall="0 mol/m^3", size=0.05):
    data = channel(IN, size=size)
    given = {"left": {"A": "2 mol/m^3"}, "bottom": {"A": wall}}
    data["physics"] = {"reactor": {
        "type": "species.transport2d", "species": {"A": {"diffusion_coefficient": "0.01 m^2/s"}},
        "flow": {"model": "flow.navier_stokes2d", "prescribed_velocity": data["physics"]["flow"]["prescribed_velocity"]},
        "prescribed_concentration": {k: given[k] for k in order}}}
    return data


def test_v11_the_other_kinds_solve_the_same_flow():
    flow = solved(channel(IN))
    block = {"prescribed_velocity": channel(IN)["physics"]["flow"]["prescribed_velocity"]}
    conjugate = channel(IN)
    conjugate["materials"]["fluid"].update(THERMAL)
    conjugate["physics"] = {"cooling": {"type": "thermal.conjugate2d", "flow": {"model": "flow.navier_stokes2d", **block, "traction": OPEN},
                                        "prescribed_temperature": {"left": "300 K"}}}
    buoyant = copy.deepcopy(conjugate)
    buoyant["materials"]["fluid"]["isobaric_expansion_coefficient"] = "0.003 1/K"
    buoyant["physics"] = {"cooling": {"type": "thermal.buoyant2d", "reference_temperature": "300 K",
                                      "gravitational_acceleration": ["0 m/s^2", "0 m/s^2"],
                                      "flow": {**block, "traction": OPEN},
                                      "prescribed_temperature": {"left": "300 K"}}}
    for data, field in ((conjugate, lambda r: r.flow.velocity), (buoyant, lambda r: r.engine.velocity),
                        (species(size=0.1), lambda r: r.flow.solved.velocity)):
        velocity = np.asarray(field(solved(data)))
        assert np.max(np.abs(velocity - flow.velocity)) <= 1e-9 * 1.5 * MEAN, data["physics"]


def test_v17_a_species_inlet_beside_a_wall_of_another_concentration():
    a, b = solved(species()), solved(species(("bottom", "left")))
    assert a.concentration["A"].tobytes() == b.concentration["A"].tobytes()
    inflow = a.final.prescribed_inflow["A"]["left"]
    assert inflow["requested"] == pytest.approx(2.0 * MEAN * HEIGHT, rel=1e-9)
    assert inflow["actual"] == pytest.approx(inflow["requested"], rel=1e-9)
    balance = a.solved.balance["A"]
    assert abs(balance["closure"]) <= 1e-9 * inflow["requested"]
    assert not [d for d in a.doc.diagnostics if d.code in ("W-PRESCRIBED-INFLOW", "W-INFLOW-NO-INLET")]


def test_a_species_inflow_without_a_value_is_noted():
    data = species(("bottom",))
    doc = Document.from_dict(data)
    doc.validate()
    assert [d.path for d in doc.diagnostics if d.code == "W-INFLOW-NO-INLET"] == ["physics.reactor.prescribed_concentration.left"]


# ----------------------------------------------------------------------------- V12, V16: refusals

def refusal(data, validate_only):
    with pytest.raises(DocumentError) as info:
        doc = Document.from_dict(data)
        doc.validate()
        if not validate_only:
            run(doc, verbose=False)
    return info.value


ROWS = [(0.0, 0.0, 0.0, 0.0), (0.0, 0.2, 0.1, 0.0), (0.0, 0.5, 0.0, 0.0)]
LEFT = "physics.flow.prescribed_velocity.left"


@pytest.mark.parametrize("inlet, code, path", [
    ({"profile": "parabolic", "mean_velocity": ["1 m/s", "0 m/s"]}, "E-VALUE-FORM", ".profile"),
    ({"mean_velocity": ["1 m/s", "0 m/s"]}, "E-KEY-MISSING", ".profile"),
    ({"profile": "fully_developed"}, "E-KEY-MISSING", ".mean_velocity"),
    ({**IN, "position": [["0 m", "0 m"]]}, "E-KEY-UNKNOWN", ".position"),
    ({**IN, "peak_velocity": "1 m/s"}, "E-KEY-UNKNOWN", ".peak_velocity"),
    (developed("0 m/s", "0 m/s"), "E-DOMAIN", ".mean_velocity"),
    ({"profile": "table", "position": table(ROWS)["position"]}, "E-KEY-MISSING", ".values"),
    (table(ROWS[:1]), "E-VALUE-FORM", ".values"),
    ({**table(ROWS), "values": table(ROWS[:2])["values"]}, "E-VALUE-FORM", ".values"),
    (table([ROWS[0], *ROWS]), "E-DOMAIN", ".position[1]")])
def test_v12_what_the_document_shows_is_refused_by_validate(inlet, code, path):
    found = refusal(channel(inlet), True)
    assert (found.code, found.path) == (code, LEFT + path)


@pytest.mark.parametrize("inlet, code, path, words", [
    (developed("0 m/s", "1 m/s"), "E-CONTRACT", ".mean_velocity", "does not cross it"),
    (developed("0.2 m/s", "0.1 m/s"), "E-CONTRACT", ".mean_velocity", "component along"),
    (table(ROWS[:2]), "E-CONTRACT", ".position", "covers the whole boundary"),
    (table([*ROWS[:2], (0.1, 0.3, 0.1, 0.0), ROWS[2]]), "E-CONTRACT", ".position[2]", "not on the boundary"),
    (table([ROWS[0], (0.0, 0.3, 0.1, 0.0), ROWS[1], ROWS[2]]), "E-DOMAIN", ".position", "one direction")])
def test_v12_what_the_mesh_shows_is_refused(inlet, code, path, words):
    found = refusal(channel(inlet), False)
    assert (found.code, found.path) == (code, LEFT + path) and words in str(found)


def test_v12_a_bent_or_broken_boundary_is_refused():
    data = channel(IN)
    data["geometry"]["components"]["channel"]["features"] = [
        {"name": "post", "type": "circle", "cx": 0.5, "cy": 0.25, "r": 0.1, "material": None}]
    data["physics"]["flow"]["prescribed_velocity"]["outer"] = IN
    found = refusal(data, False)
    assert (found.code, found.path) == ("E-CONTRACT", "physics.flow.prescribed_velocity.outer") and "closed" in str(found)
    data["geometry"]["components"]["channel"]["features"] = [
        {"name": "post", "type": "rect", "x": 0, "y": 0.2, "w": 0.2, "h": 0.1, "material": None}]
    data["physics"]["flow"]["prescribed_velocity"]["outer"] = REST
    found = refusal(data, False)
    assert (found.code, found.path) == ("E-CONTRACT", LEFT) and "several pieces" in str(found)
    data["physics"]["flow"]["prescribed_velocity"].update(left=REST, outer=IN)
    found = refusal(data, False)
    assert found.path == "physics.flow.prescribed_velocity.outer" and "not straight" in str(found)


@pytest.mark.parametrize("top", [None, ["0.1 m/s", "0 m/s"], developed("0 m/s", "-0.1 m/s")])
def test_v16_a_developed_flow_ends_at_walls(top):
    velocity = {"left": IN, "bottom": REST, **({"top": top} if top else {})}
    found = refusal(document(velocity=velocity), False)
    assert found.code == "E-CONTRACT" and "is not on a wall" in str(found) and "by a table" in str(found)
    assert found.path in (LEFT, "physics.flow.prescribed_velocity.top")


def test_v16_an_annulus_needs_its_inner_wall():
    data = document(velocity={"right": REST, "bottom": UP}, dimension="axisymmetric", domain=(0.2, HEIGHT, 0, LENGTH))
    assert "(0.2, 0) m is not on a wall" in str(refusal(data, False))
    side = document(velocity={"bottom": REST, "top": REST, "right": developed("-0.1 m/s", "0 m/s")}, dimension="axisymmetric",
                    domain=(0, HEIGHT, 0, LENGTH))
    assert "constant z" in str(refusal(side, False))


def test_v16_a_solid_is_a_wall():
    """The floor of the channel is a solid: the profile is that of the fluid's height."""
    layer = {"name": "layer", "type": "rect", "x": 0, "y": 0, "w": LENGTH, "h": 0.125, "material": "solid"}
    data = channel(IN, features=[layer])
    data["physics"]["flow"]["prescribed_velocity"].pop("bottom")
    data["materials"]["fluid"].update(THERMAL)
    data["materials"]["solid"] = {"thermal_conductivity": "1 W/(m K)"}
    data["physics"] = {"cooling": {"type": "thermal.conjugate2d", "prescribed_temperature": {"left": "300 K"},
                                   "flow": {"model": "flow.stokes2d", **data["physics"]["flow"], "traction": OPEN}}}
    del data["physics"]["cooling"]["flow"]["type"]
    r = solved(data)
    assert float(r.flow.volumetric_flow_rate_per_depth["left"]) == pytest.approx(-MEAN * (HEIGHT - 0.125), rel=1e-9)
    data = channel(IN, features=[layer])
    data["physics"]["flow"]["prescribed_velocity"].pop("bottom")
    del data["materials"]["fluid"]
    data["materials"] = {"fluid": {"mass_density": "1 kg/m^3", "dynamic_viscosity": "0.1 Pa s"},
                         "solid": {"youngs_modulus": "1 GPa", "poisson_ratio": 0.3}}
    data["physics"] = {"fsi": {"type": "fsi.steady2d", "solid_regions": ["layer"],
                               "prescribed_velocity": data["physics"]["flow"]["prescribed_velocity"],
                               "prescribed_displacement": {"bottom": ["0 m", "0 m"], "left": ["0 m", "0 m"]}}}
    data["study"] = {"type": "single"}
    r = solved(data)
    flow = r.prescribed_flow["left"]
    assert flow["requested"][0] == pytest.approx(-MEAN * (HEIGHT - 0.125), rel=1e-12)
    assert flow["actual"][0] == pytest.approx(flow["requested"][0], rel=1e-9)
    assert r.duct_flow["reynolds_number"] == pytest.approx(2 * MEAN * (HEIGHT - 0.125) / 0.1, rel=1e-9)


def test_the_summary_names_the_profile():
    assert "left fully developed, mean ['0.2 m/s', '0 m/s']" in Document.from_dict(channel(IN)).summary()
    assert "left a table of 3 points" in Document.from_dict(channel(table(ROWS))).summary()


def test_v12_a_3d_flow_document_takes_no_profile():
    data = {"openphysics": "0.3", "name": "duct",
            "geometry": {"version": 1, "components": {"duct": {
                "dimension": "3d", "length_unit": "m", "background": {"material": "fluid"},
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1}}}},
            "materials": {"fluid": {"mass_density": "1 kg/m^3", "dynamic_viscosity": "1 Pa s"}},
            "physics": {"flow": {"type": "flow.navier_stokes3d", "prescribed_velocity": {"zmin": {
                "profile": "fully_developed", "mean_velocity": ["0 m/s", "0 m/s", "1 m/s"]}}}},
            "mesh": {"element_size": "0.5 m"}}
    found = refusal(data, True)
    assert (found.code, found.path) == ("E-VALUE-FORM", "physics.flow.prescribed_velocity.zmin")
    data["physics"]["flow"]["type"] = "flow.transient_navier_stokes3d"
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}
    found = refusal(data, True)
    assert found.code == "E-KEY-UNKNOWN" and found.path.startswith("physics.flow.prescribed_velocity.zmin.")
