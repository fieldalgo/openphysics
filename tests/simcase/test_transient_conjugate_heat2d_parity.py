# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""thermal.transient_conjugate2d warns where thermal.conjugate2d warns on the same document (independent review: the
fluid part of an inlet's conduction and the pressure drop's mesh dependence were silent here). Registered before the
code: an inlet whose conduction makes the heated part's temperature rise more than 5 % off that behind an unheated
duct warns W-INLET-CONDUCTION with its cause, through the fluid or out of the solid, each part judged as the steady
kind judges it (1 % and 5 % of the largest heat rate); within 1 % it is silent (met for a heated fluid; with a heated
wall the steady kind's own rule warns the solid part, see the page); W-PRESSURE-DROP-MESH and W-CONVECTION-CORNER
come with the steady kind's verdict and words. Each case failed before the change."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "transient_conjugate_channel.json"
METAL = {"thermal_conductivity": "70 W/(m K)", "volumetric_heat_capacity": "1.1e6 J/(m^3 K)",
         "dynamic_viscosity": "1e-3 Pa s", "mass_density": "900 kg/m^3"}


def channel(speed, wall_k, q, where, times, fluid=None, upstream=False, length=20):
    """The shipped channel without its floor flux, heated by ``q`` in the fluid between the walls, in the walls or
    both; with ``upstream`` behind an unheated duct of 20 mm (the reference)."""
    d = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    comp = d["geometry"]["components"]["channel"]
    shift = 20 if upstream else 0
    comp["domain"].update(xmin=-shift, xmax=length)
    for f in comp["features"]:
        f.update(x=-shift, w=length + shift)
    comp["features"].append({"name": "heated", "type": "rect", "x": 0, "y": 1, "w": length, "h": 2, "material": "water"})
    walls = ["lower", "upper"]
    if upstream:
        comp["features"] += [{"name": f"{w}_heated", "type": "rect", "x": 0, "y": y, "w": length, "h": 1,
                              "material": "aluminium"} for w, y in (("lower", 0), ("upper", 3))]
        walls = ["lower_heated", "upper_heated"]
    d["materials"]["aluminium"]["thermal_conductivity"] = wall_k
    if fluid:
        d["materials"]["water"].update(fluid)
    p = d["physics"]["cooling"]
    p.pop("inward_heat_flux")
    p.pop("accept", None)
    p["flow"]["prescribed_velocity"]["left"] = [speed, "0 m/s"]
    p["heat_source_density"] = {**({"heated": q} if where in ("fluid", "both") else {}),
                                **({w: q for w in walls} if where in ("solid", "both") else {})}
    d["study"]["time"]["values"] = times
    d["results"]["save_fields"] = False
    return d


def steady(tree):
    s = copy.deepcopy(tree)
    p = s["physics"]["cooling"]
    p["type"] = "thermal.conjugate2d"
    p.pop("initial_temperature")
    s["study"] = {"type": "single"}
    return s


def solved(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def told(result, code):
    return [d.message for d in result.doc.diagnostics if d.code == code]


def rise(result):
    """The largest temperature rise over the 310 K inlet at the last output, on the heated part (x >= 0)."""
    nodes, T = np.asarray(result.mesh.nodes), np.asarray(result.temperature)[-1]
    return float(T[nodes[:, 0] >= -1e-12].max() - 310.0)


@pytest.mark.slow
def test_i1_a_heated_liquid_metal_is_off_by_more_than_5_percent_and_warns_through_the_fluid():
    """Liquid metal at 20 mm/s heated by 1e7 W/m^3 between walls of 1 W/(m K): 16 % low against the duct behind an
    unheated one; before the change silent (the review)."""
    times = [0, 20, 40]
    result = solved(channel("20 mm/s", "1 W/(m K)", "1e7 W/m^3", "fluid", times, METAL))
    reference = solved(channel("20 mm/s", "1 W/(m K)", "1e7 W/m^3", "fluid", times, METAL, upstream=True))
    assert rise(result) < 0.95 * rise(reference)
    (message,) = told(result, "W-INLET-CONDUCTION")
    assert "by conduction through the entering fluid" in message and "at 40 s" in message


@pytest.mark.slow
def test_i3_both_parts_as_the_steady_kind_judges_them():
    """Water at 0.1 mm/s, the fluid and the walls (0.03 W/(m K)) heated by 1e5 W/m^3, near its steady state at 4000 s:
    each part's share as the steady kind's on the same document to 1e-3 of the largest heat rate, and the same parts
    told."""
    tree = channel("0.1 mm/s", "0.03 W/(m K)", "1e5 W/m^3", "both", [0, 2000, 4000])
    transient, still = solved(tree), solved(steady(tree))
    parts = transient.inlet_findings()["conduction"]["left"]
    expected = still.inlet_conduction(still.boundary_flows())["left"]
    assert set(parts) == set(expected) == {"solid", "fluid"}
    for part, (_rate, share, _t, _scale) in parts.items():
        assert abs(share - expected[part][1]) <= 1e-3
    (message,) = told(transient, "W-INLET-CONDUCTION")
    assert "out of the solid" in message and "by conduction through the entering fluid" in message


@pytest.mark.slow
def test_i2_a_fast_inlet_within_1_percent_is_silent():
    """Water at 10 mm/s heated between insulating walls: within 1 % of the duct behind an unheated one, no warning."""
    times = [0, 20, 60]
    result = solved(channel("10 mm/s", "0.03 W/(m K)", "1e5 W/m^3", "fluid", times))
    reference = solved(channel("10 mm/s", "0.03 W/(m K)", "1e5 W/m^3", "fluid", times, upstream=True))
    assert abs(rise(result) - rise(reference)) <= 0.01 * rise(reference)
    assert not told(result, "W-INLET-CONDUCTION")


@pytest.mark.slow
@pytest.mark.parametrize("length, warns", [(6, True), (60, False)])
def test_p1_p2_the_pressure_drop_as_in_the_steady_kind(length, warns):
    """The shipped channel 6 mm long (its drop grows with the mesh, as the review measured) and 60 mm long (it does
    not): the steady kind's verdict and words."""
    tree = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    comp = tree["geometry"]["components"]["channel"]
    comp["domain"]["xmax"] = length
    for f in comp["features"]:
        f["w"] = length
    tree["physics"]["cooling"].pop("accept", None)
    tree["results"]["save_fields"] = False
    transient, still = told(solved(tree), "W-PRESSURE-DROP-MESH"), told(solved(steady(tree)), "W-PRESSURE-DROP-MESH")
    assert bool(transient) is warns and transient == still


@pytest.mark.slow
def test_a_convection_corner_as_in_the_steady_kind():
    """A convective top wall of 1e6 W/(m^2 K) meeting a held outlet at 1 mm elements: W-CONVECTION-CORNER, as in the
    steady kind."""
    tree = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    p = tree["physics"]["cooling"]
    p.pop("accept", None)
    p["convection"] = {"top": {"heat_transfer_coefficient": "1e6 W/(m^2 K)", "ambient_temperature": "300 K"}}
    p["prescribed_temperature"]["right"] = "310 K"
    tree["mesh"]["element_size"] = "1 mm"
    tree["study"]["time"]["values"] = [0, 30, 120]
    tree["results"]["save_fields"] = False
    transient, still = told(solved(tree), "W-CONVECTION-CORNER"), told(solved(steady(tree)), "W-CONVECTION-CORNER")
    assert transient and transient == still


def hot_start():
    """The shipped channel without its floor flux, started at 330 K behind a 310 K inlet on 1 mm elements: the walls'
    ends at the inlet store heat in the first steps."""
    tree = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    p = tree["physics"]["cooling"]
    p.pop("accept", None)
    p.pop("inward_heat_flux")
    p["initial_temperature"] = "330 K"
    tree["mesh"]["element_size"] = "1 mm"
    tree["study"]["time"]["values"] = [0, 0.2, 10]
    tree["results"]["save_fields"] = False
    return solved(tree)


def test_the_stored_heat_at_a_point_shared_with_the_fluid_is_the_solid_elements_mass_times_the_last_step():
    """At the inlet's points shared by a wall and the fluid, the solid part adds the walls' stored heat over the step
    that ends at the output: their mass (here from galerkin's own P2 quadrature) times (T - T_start) / h. Checked to
    1e-12 against that sum, and the term is part of the solid part (a known term added there moves it by its sum).
    The term is small at the shared points (1e-5 of the run's scale in the measured cases), so this is where its
    removal is seen."""
    import galerkin._electrostatics_p2 as p2
    from simcase import transient_conjugate_heat2d as kind
    from simcase.conjugate_common import _dof_cells, fixed_dofs
    result = hot_start()
    at = kind._Instant(result, 1, result.run_scale())
    mesh, order = result.mesh, result.heat.element_order
    cells = _dof_cells(mesh, order, 2)
    fluid = {i for i, n in enumerate(mesh.region_names) if n in set(result.prepared.fluid_regions)}
    in_fluid = np.isin(np.asarray(mesh.regions), list(fluid))
    on_solid, on_fluid = np.zeros(cells.max() + 1, bool), np.zeros(cells.max() + 1, bool)
    on_solid[cells[~in_fluid].ravel()] = True
    on_fluid[cells[in_fluid].ravel()] = True
    shared = on_solid & on_fluid
    _grad, area, bary, weights, _points = p2.affine_geometry(mesh)
    phi = p2.basis(bary) if order == 2 else bary
    rho_c = np.array([float(result.rho_c[mesh.region_names[r]]) for r in np.asarray(mesh.regions)])
    rate = (np.asarray(result.heat.temperature[1]) - np.asarray(result.heat.step_start_temperature_at_output[1])) \
        / float(result.heat.step_size_at_output[1])
    expected = np.zeros(len(shared))
    for t in np.flatnonzero(~in_fluid):
        local = rho_c[t] * area[t] * np.einsum("q,qi,qj->ij", weights, phi, phi)
        expected[cells[t]] += local @ rate[cells[t]]
    expected = np.where(shared, expected, 0.0)
    got = at._solid_storage(cells, in_fluid, shared)
    assert np.any(expected != 0.0)
    assert np.max(np.abs(got - expected)) <= 1e-12 * np.max(np.abs(expected))
    held = np.array(sorted(fixed_dofs(mesh, order, 2, ["left"])), dtype=int)
    marked = held[shared[held]]
    base = at.inlet_heat(["left"])["left"]["solid"]
    at._solid_storage = lambda cells, in_fluid, shared: got + np.where(shared, 1.0, 0.0)
    assert at.inlet_heat(["left"])["left"]["solid"] - base == pytest.approx(len(marked), rel=1e-9)


@pytest.mark.slow
def test_i2_ordinary_documents_warn_of_an_inlet_only_where_the_steady_kind_does():
    """The shipped example and 18 copper plates under water (10, 20 and 50 mm/s; 1e4, 2e4 and 5e4 W/m^2 from below;
    the inlet named on the water alone or on the whole side): the inlet codes and paths are the steady kind's."""
    import itertools
    import test_transient_conjugate_heat2d_inlets as plates
    def inlet_codes(result):
        return sorted((d.code, d.path) for d in result.doc.diagnostics if d.code.startswith("W-INLET"))
    example = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    assert inlet_codes(solved(example)) == inlet_codes(solved(steady(example)))
    for speed, flux, inlet in itertools.product(("10 mm/s", "20 mm/s", "50 mm/s"), ("1e4 W/m^2", "2e4 W/m^2", "5e4 W/m^2"),
                                                ("entry", "left")):
        found = []
        for transient in (True, False):
            tree = plates.channel(inlet, {inlet: "300 K"}, "0.5 mm", transient=transient, speed=speed)
            tree["physics"]["cooling"]["inward_heat_flux"] = {"bottom": flux}
            found.append(inlet_codes(solved(tree)))
        assert found[0] == found[1], (speed, flux, inlet)


@pytest.mark.slow
@pytest.mark.parametrize("start", ["330 K", "293.15 K"])
def test_b1_a_start_away_from_the_inlets_temperature_does_not_hide_the_inlet(start):
    """Liquid metal at 20 mm/s heated between walls of 1 W/(m K), from a start away from its 310 K inlet: the heating or
    cooling of the first steps fills the run's scale (5.5e4 W/m against 400 W/m from 310 K), and the inlet that is 25 %
    off at the end (in a region's mean temperature) was silent. Judged also against each settled step's own scale, it
    warns, at a settled time (registered B1; before the change silent)."""
    times = [0, 100, 200, 300]
    tree = channel("20 mm/s", "1 W/(m K)", "1e7 W/m^3", "fluid", times, METAL)
    tree["physics"]["cooling"]["initial_temperature"] = start
    result = solved(tree)
    (message,) = told(result, "W-INLET-CONDUCTION")
    assert "by conduction through the entering fluid" in message
    assert "of the largest heat rate of the settled step that ends there" in message
    assert not told(result, "I-INLET-UNSETTLED")


@pytest.mark.slow
@pytest.mark.parametrize("start, end", [("330 K", 1.7371), ("293.15 K", 3.7915)])
def test_b6_a_run_that_ends_before_it_settles_says_its_inlet_was_not_judged(start, end):
    """The B1 channel ended early, while its last step is still about 60 % storage: the inlet, 56 % (330 K) and 172 %
    (293.15 K) off at that end against the channel behind an unheated duct, is silent, as no settled step is judged
    against its own scale. Raising SETTLED_SHARE to 0.6 does not judge these ends either; the run says that its inlet
    was not judged (I-INLET-UNSETTLED, before the change silent)."""
    tree = channel("20 mm/s", "1 W/(m K)", "1e7 W/m^3", "fluid", [0, end / 2, end], METAL)
    tree["physics"]["cooling"]["initial_temperature"] = start
    result = solved(tree)
    assert not told(result, "W-INLET-CONDUCTION") and not told(result, "W-INLET-TEMPERATURE")
    (message,) = told(result, "I-INLET-UNSETTLED")
    assert "outputs before the run settles do not judge the inlet's conduction" in message
    assert "or put an unheated duct before the inlet and compare the temperatures" in message
    assert [d.path for d in result.doc.diagnostics if d.code == "I-INLET-UNSETTLED"] == [
        "physics.cooling.prescribed_temperature.left"]


@pytest.mark.slow
@pytest.mark.parametrize("start", ["330 K", "293.15 K", "311 K"])
def test_b3_a_run_that_relaxes_to_the_inlets_temperature_gives_no_inlet_warning(start):
    """The shipped channel without its floor flux, from a start away from its 310 K inlet: everything relaxes to 310 K
    and every heat rate goes to 0. Its steps are mostly storage, so no step is judged against its own scale, and no
    inlet warning comes (registered B3)."""
    tree = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    p = tree["physics"]["cooling"]
    p.pop("accept", None)
    p.pop("inward_heat_flux")
    p["initial_temperature"] = start
    tree["study"]["time"]["values"] = [0, 5, 20, 60, 200]
    tree["results"]["save_fields"] = False
    result = solved(tree)
    assert not [d for d in result.doc.diagnostics if d.code.startswith("W-INLET")]


@pytest.mark.slow
@pytest.mark.parametrize("start", ["330 K", "293.15 K"])
def test_b7_a_run_at_rest_at_the_inlets_temperature_is_not_judged_on_round_off(start):
    """The shipped channel without its floor flux and with walls of 1 W/(m K), from a start away from its 310 K inlet,
    to 1000 s: everything is at 310 K and every heat rate is round-off, about 1e-10 W/m against the run's 1.5e3 to
    1.8e3 W/m. Its last step counted as settled, and the inlet's round-off share of that step's round-off scale gave
    W-INLET-CONDUCTION (3.4 % and 4.5 %). A step whose scale is at most BALANCE_FLOOR of the run's is not judged, and
    such a run at rest is not told I-INLET-UNSETTLED either (before the change W-INLET-CONDUCTION)."""
    tree = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    p = tree["physics"]["cooling"]
    p.pop("accept", None)
    p.pop("inward_heat_flux")
    p["initial_temperature"] = start
    tree["materials"]["aluminium"]["thermal_conductivity"] = "1 W/(m K)"
    tree["study"]["time"]["values"] = [0, 1000]
    tree["results"]["save_fields"] = False
    result = solved(tree)
    assert not [d for d in result.doc.diagnostics if d.code.startswith("W-INLET") or d.code == "I-INLET-UNSETTLED"]
