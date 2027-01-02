# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``semiconductor.steady2d`` documents (``simcase.semiconductor2d``), the registered gates:

* S1 a document's run equals ``galerkin.semiconductor.solve_drift_diffusion`` on a mesh the test builds, by the
  SHA-256 of every field and the bits of every contact current (a pn strip at two bias points, a 2D diode with a
  partial top contact, a MOS capacitor);
* S2 the same device in other units (um and m, 1/cm^3 and 1/m^3, cm^2/(V s) and m^2/(V s), ns and s, mV and V)
  gives the same bytes;
* S3 the contact currents sum to zero within the engine's rounding at every point, a depth scales them exactly,
  and a current under its rounding bound is flagged (amendment H2, at -2 V);
* S4 the galerkin gates G1 (equilibrium), G2 (depletion width), G3 (ideal diode law) and G10 (MOS surface
  potential) through documents, at their thresholds;
* S6 every refusal by code and path, with no solve started, W-DEGENERATE and W-DEBYE-MESH.

S5, the stored DEVSIM record, is ``test_crosscheck_semiconductor2d_devsim.py``.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math

import numpy as np
import pytest
from scipy.constants import e, epsilon_0, k

from galerkin.mesh import Mesh, layered_rectangle_mesh, rectangle_mesh
from galerkin.semiconductor import solve_drift_diffusion
from simcase import Document, DocumentError, run
import simcase.semiconductor2d as kind

T = 300.0
VT = k * T / e


# ----------------------------------------------------------------------------- documents

def material(ni="1e16 1/m^3", mu_n="0.14 m^2/(V s)", mu_p="0.045 m^2/(V s)", eps=11.7, **extra):
    return {"relative_permittivity": eps, "intrinsic_carrier_concentration": ni, "electron_mobility": mu_n,
            "hole_mobility": mu_p, **extra}


def document(domain, features, materials, physics, element_size, *, unit="m", depth=None, tags=None,
             background="si"):
    comp = {"dimension": "2d", "length_unit": unit, "depth": depth, "domain": domain,
            "background": {"material": background}, "features": features}
    if tags:
        comp["boundary_tags"] = tags
    return {"openphysics": "0.3", "name": "device",
            "geometry": {"version": 1, "components": {"dev": comp}}, "materials": materials,
            "physics": {"dev": {"type": "semiconductor.steady2d", "temperature": "300 K", "statistics": "boltzmann",
                                **physics}},
            "mesh": {"element_size": element_size}}


def doping(donors, acceptors, unit="1/m^3"):
    return {"donor_concentration": f"{donors} {unit}", "acceptor_concentration": f"{acceptors} {unit}"}


def strip(n_a, n_d, *, length=2e-6, height=1e-8, h=1e-8, volts=(0.0,), recombination=(), extra_material=None,
          bias_step=None):
    """An abrupt pn strip, p (background) on the left half, n on the right; one row of cells when height <= h."""
    physics = {"recombination": list(recombination),
               "doping": {"background": doping(0, n_a), "n_side": doping(n_d, 0)},
               "contacts": {"anode": {"type": "ohmic", "boundary": "left",
                                      "voltage": {"unit": "V", "values": list(volts)}},
                            "cathode": {"type": "ohmic", "boundary": "right", "voltage": "0 V"}}}
    if bias_step is not None:
        physics["bias_step"] = bias_step
    return document({"xmin": 0, "xmax": length, "ymin": 0, "ymax": height},
                    [{"name": "n_side", "type": "rect", "x": length / 2, "y": 0, "w": length / 2, "h": height,
                      "material": "si"}],
                    {"si": material(**(extra_material or {}))}, physics, f"{h} m")


def digest(result) -> dict:
    """SHA-256 of every field array and the float bits of every contact current, per point."""
    out = {key: hashlib.sha256(np.ascontiguousarray(getattr(result, "arrays")()[key]).tobytes()).hexdigest()
           for key in kind.FIELDS}
    out["currents"] = {c: [float(v).hex() for v in rows["inward_current"]] for c, rows in result.currents().items()}
    return out


def api_digest(sweep, contacts) -> dict:
    points = [sweep.equilibrium, *sweep.results]
    out = {key: hashlib.sha256(np.ascontiguousarray(np.stack([np.asarray(getattr(r, key), dtype=float)
                                                               for r in points])).tobytes()).hexdigest()
           for key in kind.FIELDS}
    out["currents"] = {c: [float(r.inward_current_per_depth[tag]).hex() for r in points] for c, tag in contacts.items()}
    return out


# ----------------------------------------------------------------------------- S1

def test_s1a_a_pn_strip_equals_the_api_by_sha256():
    tree = strip(1e22, 1e22, volts=[0.1, 0.3])
    result = run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    mesh = layered_rectangle_mesh([1e-6, 2e-6], 1e-8, [100, 100], 1, region_names=["background", "n_side"])
    assert np.array_equal(result.mesh.nodes, mesh.nodes) and np.array_equal(result.mesh.triangles, mesh.triangles)
    sweep = solve_drift_diffusion(
        mesh, relative_permittivity={"background": 11.7, "n_side": 11.7}, temperature=T,
        intrinsic_carrier_concentration={"background": 1e16, "n_side": 1e16},
        electron_mobility={"background": 0.14, "n_side": 0.14}, hole_mobility={"background": 0.045, "n_side": 0.045},
        donor_concentration={"background": 0.0, "n_side": 1e22}, acceptor_concentration={"background": 1e22, "n_side": 0.0},
        ohmic_contacts={"left": [0.1, 0.3], "right": 0.0}, method="newton", bias_step=0.05)
    assert digest(result) == api_digest(sweep, {"anode": "left", "cathode": "right"})
    assert_balanced(result)
    assert len(result.points) == 3 and result.points[0] is result.sweep.equilibrium


def partial_contact_diode(well_volts=(0.0, -0.2), substrate_volts=(0.0, 0.1), unit="um"):
    """A p substrate with an n column; contacts on a top segment over the column and a bottom segment under the
    substrate. Its y interval, 0.9 um at element_size 0.03 um, is 30 divisions exactly (doubles: 31; K9)."""
    s = 1.0 if unit == "um" else 1e-6
    physics = {"recombination": [],
               "doping": {"column": doping(1e23, 0), "background": doping(0, 1e22)},    # not in region order (K2)
               "contacts": {"well": {"type": "ohmic", "boundary": "well_pad",
                                     "voltage": {"unit": "V", "values": list(well_volts)}},
                            "substrate": {"type": "ohmic", "boundary": "substrate_pad",
                                          "voltage": {"unit": "V", "values": list(substrate_volts)}}}}
    return document({"xmin": 0, "xmax": 1.8 * s, "ymin": 0, "ymax": 0.9 * s},
                    [{"name": "column", "type": "rect", "x": 0.6 * s, "y": 0, "w": 0.6 * s, "h": 0.9 * s,
                      "material": "si"},
                     {"name": "well_seg", "type": "segment", "points": [[0.6 * s, 0.9 * s], [1.2 * s, 0.9 * s]]},
                     {"name": "sub_seg", "type": "segment", "points": [[0, 0], [0.3 * s, 0]]}],
                    {"si": material()}, physics, f"{0.03 * s:g} {unit}", unit=unit,
                    tags=[{"tag": "well_pad", "select": {"boundary": {"feature": "well_seg"}}},
                          {"tag": "substrate_pad", "select": {"boundary": {"feature": "sub_seg"}}}])


def test_s1b_a_diode_with_partial_contacts_equals_the_api_by_sha256():
    result = run(Document.from_dict(partial_contact_diode()), verbose=False)
    # the substrate segment's end at 0.3 um is a grid line: [0, 0.6] um is two intervals of 10 divisions
    x = np.concatenate([np.linspace(0.0, 3e-07, 11), np.linspace(3e-07, 6e-07, 11)[1:],
                        np.linspace(6e-07, 1.2e-06, 21)[1:], np.linspace(1.2e-06, 1.8e-06, 21)[1:]])
    y = np.linspace(0.0, 9e-07, 31)
    assert len(y) - 1 == 30                                     # exact rationals; ceil(0.9/0.03) in doubles is 31
    base = rectangle_mesh(1.0, 1.0, len(x) - 1, len(y) - 1)
    col = np.rint(base.nodes[:, 0] * (len(x) - 1)).astype(int)
    row = np.rint(base.nodes[:, 1] * (len(y) - 1)).astype(int)
    nodes = np.column_stack([x[col], y[row]])
    tc, tr = np.min(col[base.triangles], axis=1), np.min(row[base.triangles], axis=1)
    regions = np.where((tc >= 20) & (tc < 40), 1, 0)
    top = np.flatnonzero((row == len(y) - 1) & (col >= 20) & (col <= 40))
    top = top[np.argsort(col[top])]
    bottom = np.flatnonzero((row == 0) & (col <= 10))
    bottom = bottom[np.argsort(col[bottom])]
    boundary = dict(base.boundary, well_pad=top, substrate_pad=bottom)
    edges = dict(base.boundary_edges, well_pad=np.column_stack([top[:-1], top[1:]]),
                 substrate_pad=np.column_stack([bottom[:-1], bottom[1:]]))
    mesh = Mesh(nodes, base.triangles, boundary, edges, regions, ["background", "column"])
    assert np.array_equal(result.mesh.nodes, mesh.nodes)
    assert np.array_equal(result.mesh.regions, mesh.regions)
    assert np.array_equal(result.mesh.boundary["well_pad"], top)
    sweep = solve_drift_diffusion(
        mesh, relative_permittivity={"background": 11.7, "column": 11.7}, temperature=T,
        intrinsic_carrier_concentration={"background": 1e16, "column": 1e16},
        electron_mobility={"background": 0.14, "column": 0.14}, hole_mobility={"background": 0.045, "column": 0.045},
        donor_concentration={"background": 0.0, "column": 1e23}, acceptor_concentration={"background": 1e22, "column": 0.0},
        ohmic_contacts={"well_pad": [0.0, -0.2], "substrate_pad": [0.0, 0.1]}, method="newton", bias_step=0.05)
    assert digest(result) == api_digest(sweep, {"well": "well_pad", "substrate": "substrate_pad"})
    assert_balanced(result)


def mos(oxide_h, near_h, far_h, height, gates, eps_oxide=3.9, phi_ms="0 V", lifetime="1e-07 s"):
    """The galerkin MOS strip along x: a 10 nm oxide (the gate on its left side), 0.2 um near and 0.8 um far
    silicon (the body contact on the right); one row of cells (height at most the smallest element size)."""
    si = material(electron_lifetime=lifetime, hole_lifetime=lifetime)
    physics = {"recombination": ["srh"], "insulator_regions": ["oxide"],
               "doping": {"background": doping(0, 1e23), "near": doping(0, 1e23)},
               "contacts": {"gate": {"type": "gate", "boundary": "left", "gate_work_function_from_midgap": phi_ms,
                                     "voltage": {"unit": "V", "values": list(gates)}},
                            "body": {"type": "ohmic", "boundary": "right", "voltage": "0 V"}}}
    tree = document({"xmin": 0, "xmax": 1.01e-6, "ymin": 0, "ymax": height},
                    [{"name": "oxide", "type": "rect", "x": 0, "y": 0, "w": 1e-8, "h": height, "material": "sio2",
                      "element_size": oxide_h},
                     {"name": "near", "type": "rect", "x": 1e-8, "y": 0, "w": 2e-7, "h": height, "material": "si",
                      "element_size": near_h}],
                    {"si": si, "sio2": {"relative_permittivity": eps_oxide}}, physics, far_h)
    return tree


def test_s1c_a_mos_capacitor_equals_the_api_by_sha256():
    tree = mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [-1.0, 0.0, 0.5], phi_ms="-300 mV")   # a nonzero phi_ms (K3)
    result = run(Document.from_dict(tree), verbose=False)
    mesh = layered_rectangle_mesh([1e-8, 2.1e-7, 1.01e-6], 1e-9, [10, 100, 50], 1,
                                  region_names=["oxide", "near", "background"])
    assert np.array_equal(result.mesh.nodes, mesh.nodes)
    sweep = solve_drift_diffusion(
        mesh, relative_permittivity={"oxide": 3.9, "near": 11.7, "background": 11.7}, temperature=T,
        intrinsic_carrier_concentration={"near": 1e16, "background": 1e16},
        electron_mobility={"near": 0.14, "background": 0.14}, hole_mobility={"near": 0.045, "background": 0.045},
        donor_concentration={"near": 0.0, "background": 0.0}, acceptor_concentration={"near": 1e23, "background": 1e23},
        electron_lifetime={"near": 1e-7, "background": 1e-7}, hole_lifetime={"near": 1e-7, "background": 1e-7},
        insulator_regions=["oxide"], ohmic_contacts={"right": 0.0}, gate_contacts={"left": [-1.0, 0.0, 0.5]},
        work_function_difference={"left": -0.3}, method="newton", bias_step=0.05)
    assert digest(result) == api_digest(sweep, {"gate": "left", "body": "right"})


# ----------------------------------------------------------------------------- S2

def si_strip():
    return strip(1e22, 1e22, volts=[0.0, 0.1], recombination=["srh"],
                 extra_material={"electron_lifetime": "1e-07 s", "hole_lifetime": "1e-07 s"})


def in_um(tree):
    comp = tree["geometry"]["components"]["dev"]
    comp["length_unit"] = "um"
    comp["domain"] = {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 0.01}
    comp["features"][0].update(x=1, w=1, h=0.01)
    tree["mesh"]["element_size"] = "0.01 um"


def in_per_cm3(tree):
    tree["materials"]["si"]["intrinsic_carrier_concentration"] = "1e10 1/cm^3"
    tree["physics"]["dev"]["doping"] = {"background": doping(0, "1e16", "1/cm^3"),
                                        "n_side": doping("1e16", 0, "1/cm^3")}


def in_cm2(tree):
    tree["materials"]["si"].update(electron_mobility="1400 cm^2/(V s)", hole_mobility="450 cm^2/(V s)")


def in_ns(tree):
    tree["materials"]["si"].update(electron_lifetime="100 ns", hole_lifetime="100 ns")


def in_mv(tree):
    contacts = tree["physics"]["dev"]["contacts"]
    contacts["anode"]["voltage"] = {"unit": "mV", "values": [0, 100]}
    contacts["cathode"]["voltage"] = "0 mV"


@pytest.fixture(scope="module")
def si_run():
    return run(Document.from_dict(si_strip()), verbose=False)


@pytest.mark.parametrize("change", [in_um, in_per_cm3, in_cm2, in_ns, in_mv], ids=lambda f: f.__name__)
def test_s2_other_units_give_the_same_bytes(si_run, change):
    tree = si_strip()
    change(tree)
    other = run(Document.from_dict(tree), verbose=False)
    assert np.array_equal(si_run.mesh.nodes, other.mesh.nodes)
    assert digest(si_run) == digest(other)


# ----------------------------------------------------------------------------- S3

def assert_balanced(result):
    s = result.summary()
    imbalance = s["current_imbalance_per_depth" if "current_imbalance_per_depth" in s else "current_imbalance"]
    for value, bound in zip(imbalance["values"], s["current_imbalance_bound"]["values"]):
        assert abs(value) <= bound, (value, bound)


def test_s3_currents_balance_and_a_depth_scales_them_exactly():
    a = run(Document.from_dict(partial_contact_diode()), verbose=False)
    assert_balanced(a)
    tree = partial_contact_diode()
    tree["geometry"]["components"]["dev"]["depth"] = "1 um"
    b = run(Document.from_dict(tree), verbose=False)
    assert_balanced(b)
    for c in a.currents():
        assert b.currents()[c]["inward_current"] == [v * 1e-6 for v in a.currents()[c]["inward_current"]]
    assert "inward_current" in b.summary()["contacts"]["well"]
    assert b.summary()["contacts"]["well"]["inward_current"]["unit"] == "A"


def test_h2_a_current_under_its_rounding_bound_is_flagged():
    tree = strip(1e22, 1e22, volts=[-2.0, 0.3], recombination=["srh"],
                 extra_material={"electron_lifetime": "1e-07 s", "hole_lifetime": "1e-07 s"}, bias_step="0.5 V")
    result = run(Document.from_dict(tree), verbose=False)
    assert_balanced(result)
    for c, rows in result.currents().items():
        ratios = [abs(i) / b for i, b in zip(rows["inward_current"], rows["rounding_bound"])]
        print(f"H2 {c}: |I| / bound at the equilibrium, -2 V, 0.3 V: {[f'{r:.3g}' for r in ratios]}")
        assert rows["below_rounding"] == [abs(i) <= b for i, b in zip(rows["inward_current"], rows["rounding_bound"])]
        assert rows["below_rounding"][0] is True and rows["below_rounding"][2] is False
    lines = result.iv_csv().splitlines()
    assert lines[0].split(",")[1:5] == ["anode_voltage_V", "anode_current_A_per_m", "anode_rounding",
                                        "anode_below_rounding"]
    assert lines[1].split(",")[4] == "true"


# ----------------------------------------------------------------------------- S4

def contact_nodes(result, tag):
    return np.asarray(result.mesh.boundary[tag])


@pytest.mark.parametrize("n_doping", [1e22, 1e24])
def test_s4a_g1_the_equilibrium_of_an_abrupt_strip(n_doping):
    from test_semiconductor import current_scale
    result = run(Document.from_dict(strip(n_doping, n_doping)), verbose=False)
    eq = result.sweep.equilibrium
    semi = eq.semiconductor_nodes
    np_ratio = eq.electron_concentration[semi] * eq.hole_concentration[semi] / 1e16 ** 2 - 1
    assert np.max(np.abs(np_ratio)) <= 1e-9
    psi = eq.electric_potential
    built = psi[contact_nodes(result, "right")].mean() - psi[contact_nodes(result, "left")].mean()
    assert abs(built - 2 * VT * math.asinh(n_doping / (2 * 1e16))) <= 1e-12
    scale = current_scale(n_doping, 1e16)
    assert all(abs(v) <= 1e-10 * scale for v in eq.inward_current_per_depth.values())
    assert_balanced(result)


def test_s4b_g2_the_depletion_width_of_the_abrupt_junction():
    from galerkin import _drift_diffusion as dd                 # the test's own measurement of the charge
    n_doping, ni, length, height = 1e23, 1e16, 4e-6, 5e-9
    tree = strip(n_doping, n_doping, length=length, height=height, h=5e-9, volts=[0.0, -1.0, -5.0], bias_step="0.5 V")
    result = run(Document.from_dict(tree), verbose=False)
    mesh = result.mesh
    geometry = dd.box_geometry(mesh.nodes, mesh.triangles)
    n_side = mesh.regions == mesh.region_names.index("n_side")
    volume = {side: np.bincount(mesh.triangles[mask].ravel(), geometry.piece_volume[mask].ravel(),
                                minlength=len(mesh.nodes)) for side, mask in (("n", n_side), ("p", ~n_side))}
    eps = 11.7 * epsilon_0
    built_in = VT * 2 * np.arcsinh(n_doping / (2 * ni))
    for r in result.sweep.results:
        n, p = r.electron_concentration, r.hole_concentration
        width = (np.sum(volume["n"] * (n_doping - n + p)) + np.sum(volume["p"] * (n_doping + n - p))) / height / n_doping
        reverse = -r.electrode_potential["left"]
        expected = np.sqrt(2 * eps * (built_in + reverse - 2 * VT) / e * (2 / n_doping))
        print(f"G2 reverse {reverse:g} V: width / expected - 1 = {width / expected - 1:.3g}")
        assert abs(width / expected - 1.0) <= 1e-3
    assert_balanced(result)


def test_s4c_g3_the_ideal_diode_law_of_the_long_diode():
    from scipy.optimize import least_squares
    n_doping, ni, mobility, tau, height = 1e23, 1e18, 0.1, 1e-6, 2e-9
    diffusion = mobility * VT
    length = math.sqrt(diffusion * tau)
    far, mid = 1.068e-3, 2e-7                                   # far: 21 L rounded to the picometre grid (21 L = 1.0677 mm)
    physics = {"recombination": {"srh": ["background", "n_far"]},
               "doping": {"background": doping(0, n_doping), "p_mid": doping(0, n_doping),
                          "n_mid": doping(n_doping, 0), "n_far": doping(n_doping, 0)},
               "contacts": {"anode": {"type": "ohmic", "boundary": "left",
                                      "voltage": {"unit": "V", "values": [0.1, 0.15, 0.2, 0.25, 0.3]}},
                            "cathode": {"type": "ohmic", "boundary": "right", "voltage": "0 V"}}}
    si = material(ni="1e18 1/m^3", mu_n="0.1 m^2/(V s)", mu_p="0.1 m^2/(V s)", electron_lifetime="1e-06 s",
                  hole_lifetime="1e-06 s")
    rects = [{"name": "p_mid", "type": "rect", "x": far, "y": 0, "w": mid, "h": height, "material": "si",
              "element_size": "2e-09 m"},
             {"name": "n_mid", "type": "rect", "x": far + mid, "y": 0, "w": mid, "h": height, "material": "si",
              "element_size": "2e-09 m"},
             {"name": "n_far", "type": "rect", "x": far + 2 * mid, "y": 0, "w": far, "h": height, "material": "si"}]
    tree = document({"xmin": 0, "xmax": 2 * far + 2 * mid, "ymin": 0, "ymax": height}, rects, {"si": si}, physics,
                    "3.56e-06 m")
    result = run(Document.from_dict(tree), verbose=False)
    assert result.grid.cells.shape == (1, 800)
    volts = np.array([0.1, 0.15, 0.2, 0.25, 0.3])
    current = np.array([r.inward_current_per_depth["left"] for r in result.sweep.results])
    ideal = e * ni ** 2 * 2 * diffusion / (length * n_doping) * height
    fit = least_squares(lambda q: np.log(current) - np.log(q[0] * ideal * np.expm1(volts / (q[1] * VT))),
                        [1.0, 1.0], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    saturation, ideality = fit.x
    print(f"G3: I_0 / ideal - 1 = {saturation - 1:.3g}, ideality - 1 = {ideality - 1:.3g}")
    assert abs(saturation - 1.0) <= 1e-2 and abs(ideality - 1.0) <= 5e-3
    assert_balanced(result)


def test_s4d_g10_the_mos_surface_potential_against_the_first_integral():
    from test_semiconductor import mos_surface_potential_exact
    gates = [-1.0, 0.0, 0.5]
    tree = mos("2.5e-10 m", "5e-10 m", "4e-09 m", 2.5e-10, gates)          # the galerkin test's finest level
    result = run(Document.from_dict(tree), verbose=False)
    assert result.grid.cells.shape == (1, 640)
    interface = np.isclose(result.mesh.nodes[:, 0], 1e-8, rtol=0, atol=1e-15)
    for g, r in zip(gates, result.sweep.results):
        error = abs(r.electric_potential[interface].mean() - mos_surface_potential_exact(g, 0.0, 3.9))
        print(f"G10 gate {g:g} V: |psi_s - exact| = {error:.3g} V")
        assert error <= 1e-3
    assert_balanced(result)


# ----------------------------------------------------------------------------- S6

@pytest.fixture
def solves(monkeypatch):
    """Counts the engine calls; a refusal must come before any."""
    import galerkin.semiconductor as engine
    calls = []
    real = engine.solve_drift_diffusion

    def counted(*args, **kwargs):
        calls.append(1)
        return real(*args, **kwargs)
    monkeypatch.setattr(engine, "solve_drift_diffusion", counted)
    return calls


def refused(tree, solves):
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(tree), verbose=False)
    assert solves == []
    return caught.value.code, caught.value.path, str(caught.value)


def pn(**extra):
    return strip(1e22, 1e22, volts=[0.0, 0.1], **extra)


def corner_pair():
    """Two semiconductor rects of different ni that meet at one corner node only, in an oxide background."""
    oxide = {"relative_permittivity": 3.9}
    physics = {"recombination": [], "insulator_regions": ["background"],
               "doping": {"a": doping(0, 1e22), "b": doping(1e22, 0)},
               "contacts": {"anode": {"type": "ohmic", "boundary": "pad_a", "voltage": "0 V"},
                            "cathode": {"type": "ohmic", "boundary": "pad_b", "voltage": "0 V"}}}
    return document({"xmin": 0, "xmax": 2e-6, "ymin": 0, "ymax": 2e-6},
                    [{"name": "a", "type": "rect", "x": 0, "y": 0, "w": 1e-6, "h": 1e-6, "material": "si"},
                     {"name": "b", "type": "rect", "x": 1e-6, "y": 1e-6, "w": 1e-6, "h": 1e-6, "material": "si2"},
                     {"name": "seg_a", "type": "segment", "points": [[0, 0], [0, 5e-7]]},
                     {"name": "seg_b", "type": "segment", "points": [[2e-6, 1.5e-6], [2e-6, 2e-6]]}],
                    {"si": material(), "si2": material(ni="2e16 1/m^3"), "oxide": oxide}, physics, "1e-07 m",
                    background="oxide",
                    tags=[{"tag": "pad_a", "select": {"boundary": {"feature": "seg_a"}}},
                          {"tag": "pad_b", "select": {"boundary": {"feature": "seg_b"}}}])


def edit(tree, path, value=None, delete=False):
    *head, last = path
    node = tree
    for key in head:
        node = node[key]
    if delete:
        del node[last]
    else:
        node[last] = value
    return tree


P = ["physics", "dev"]
C = P + ["contacts"]
M = ["materials"]
F = ["geometry", "components", "dev", "features"]


def heterojunction():
    tree = pn()
    tree["materials"]["si2"] = material(ni="2e16 1/m^3")
    tree["geometry"]["components"]["dev"]["features"][0]["material"] = "si2"
    return tree


def ohmic_on_oxide():
    tree = mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [0.0])
    gate = tree["physics"]["dev"]["contacts"]["gate"]
    gate["type"] = "ohmic"
    del gate["gate_work_function_from_midgap"]
    return tree


def gate_on_silicon():
    """A second gate on a top segment over the silicon (the body stays the ohmic contact)."""
    tree = mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [0.0])
    comp = tree["geometry"]["components"]["dev"]
    comp["features"].append({"name": "top_seg", "type": "segment", "points": [[5e-7, 1e-9], [6e-7, 1e-9]]})
    comp["boundary_tags"] = [{"tag": "top_pad", "select": {"boundary": {"feature": "top_seg"}}}]
    tree["physics"]["dev"]["contacts"]["top_gate"] = {"type": "gate", "boundary": "top_pad",
                                                      "gate_work_function_from_midgap": "0 V", "voltage": "0 V"}
    return tree


def shared_node():
    tree = partial_contact_diode()
    edit(tree, F + [1, "points"], [[0.3e-6, 0], [0.6e-6, 0]])
    return tree


def side_named_pad():
    """The top segment over the column tagged "top": the mesh would put the contact on the whole top side."""
    tree = partial_contact_diode()
    tree["geometry"]["components"]["dev"]["boundary_tags"][0]["tag"] = "top"
    tree["physics"]["dev"]["contacts"]["well"]["boundary"] = "top"
    return tree


def one_tag_on_two_segments():
    tree = partial_contact_diode()
    tree["geometry"]["components"]["dev"]["boundary_tags"][1]["tag"] = "well_pad"
    return tree


def floating_silicon():
    """The MOS strip with a second oxide between the near and far silicon: the near part touches no ohmic contact."""
    tree = mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [-1.0])
    tree["geometry"]["components"]["dev"]["features"].append(
        {"name": "barrier", "type": "rect", "x": 2.1e-7, "y": 0, "w": 5e-8, "h": 1e-9, "material": "sio2",
         "element_size": "1e-08 m"})
    tree["physics"]["dev"]["insulator_regions"] = ["oxide", "barrier"]
    return tree


REFUSALS = {
    "statistics": (lambda: edit(pn(), P + ["statistics"], "fermi_dirac"), "E-STATISTICS", "physics.dev.statistics"),
    "heterojunction": (heterojunction, "E-HETEROJUNCTION", "materials.si2.intrinsic_carrier_concentration"),
    "heterojunction_corner": (corner_pair, "E-HETEROJUNCTION", "materials.si2.intrinsic_carrier_concentration"),
    "ohmic_on_insulator": (ohmic_on_oxide, "E-CONTACT-MATERIAL", "physics.dev.contacts.gate.boundary"),
    "gate_on_semiconductor": (gate_on_silicon, "E-CONTACT-MATERIAL", "physics.dev.contacts.top_gate.boundary"),
    "span_off_its_side": (lambda: edit(partial_contact_diode(), F + [1, "points"], [[0.6e-6, 0.8e-6], [1.2e-6, 0.8e-6]]),
                          "E-CONTACT-SPAN", "geometry.components.dev.features[1]"),
    "contacts_share_a_node": (shared_node, "E-CONTACT-SPAN", "physics.dev.contacts.substrate.boundary"),
    "bias_lengths": (lambda: partial_contact_diode(substrate_volts=(0.0, 0.1, 0.2)), "E-BIAS-LENGTHS",
                     "physics.dev.contacts"),
    "side_named_partial_segment": (side_named_pad, "E-CONTACT-SPAN", "geometry.components.dev.boundary_tags"),
    "one_tag_on_two_segments": (one_tag_on_two_segments, "E-CONTACT-SPAN", "geometry.components.dev.boundary_tags"),
    "floating_semiconductor": (floating_silicon, "E-CONTACT-MATERIAL", "physics.dev.contacts"),
    "empty_voltage_list": (lambda: strip(1e22, 1e22, volts=[]), "E-VALUE-FORM", "physics.dev.contacts.anode.voltage"),
    "polygon": (lambda: edit(pn(), F + [0], {"name": "n_side", "type": "polygon", "material": "si",
                                             "points": [[1e-6, 0], [2e-6, 0], [2e-6, 1e-8]]}),
               "E-SHAPE", "geometry.components.dev.features[0].type"),
    "more_than_50000_nodes": (lambda: edit(pn(), ["mesh", "element_size"], "2e-10 m"), "E-DOMAIN", "mesh.element_size"),
    "rect_leaves_the_domain": (lambda: edit(pn(), F + [0, "w"], 2e-6), "E-SHAPE", "geometry.components.dev.features[0]"),
    "no_temperature": (lambda: edit(pn(), P + ["temperature"], delete=True), "E-KEY-MISSING", "physics.dev.temperature"),
    "no_statistics": (lambda: edit(pn(), P + ["statistics"], delete=True), "E-KEY-MISSING", "physics.dev.statistics"),
    "no_recombination": (lambda: edit(pn(), P + ["recombination"], delete=True), "E-KEY-MISSING",
                         "physics.dev.recombination"),
    "no_work_function": (lambda: edit(mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [0.0]),
                                      C + ["gate", "gate_work_function_from_midgap"], delete=True),
                         "E-KEY-MISSING", "physics.dev.contacts.gate.gate_work_function_from_midgap"),
    "old_work_function_key": (lambda: edit(mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [0.0]),
                                           C + ["gate", "work_function_difference"], "0 V"),
                              "E-KEY-UNKNOWN", "physics.dev.contacts.gate.work_function_difference"),
    "no_region_doping": (lambda: edit(pn(), P + ["doping", "n_side"], delete=True), "E-KEY-MISSING",
                         "physics.dev.doping.n_side"),
    "no_lifetime": (lambda: pn(recombination=["srh"]), "E-KEY-MISSING", "materials.si.electron_lifetime"),
    "carriers_on_an_insulator": (lambda: edit(mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [0.0]),
                                              M + ["sio2", "electron_mobility"], "0.14 m^2/(V s)"),
                                 "E-UNREAD", "materials.sio2.electron_mobility"),
    "insulator_doping": (lambda: edit(mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [0.0]),
                                      P + ["doping", "oxide"], doping(0, 1e22)), "E-UNREAD", "physics.dev.doping.oxide"),
    "lifetimes_without_srh": (lambda: pn(extra_material={"electron_lifetime": "1e-07 s", "hole_lifetime": "1e-07 s"}),
                              "E-UNREAD", "materials.si.electron_lifetime"),
}


@pytest.mark.parametrize("case", list(REFUSALS))
def test_s6_each_refusal_by_code_and_path_before_any_solve(case, solves):
    make, code, path = REFUSALS[case]
    got = refused(make(), solves)
    print(f"S6 {case}: {got[0]} at {got[1]}: {got[2]}")
    assert got[:2] == (code, path)


def test_h1_the_heterojunction_refusal_names_the_corner_node(solves):
    code, path, words = refused(corner_pair(), solves)
    assert code == "E-HETEROJUNCTION"
    assert "'a' and 'b'" in words and "(1e-06 m, 1e-06 m)" in words
    tree = corner_pair()                                         # the same in micrometres: the corner in um
    comp = tree["geometry"]["components"]["dev"]
    comp["length_unit"] = "um"
    comp["domain"] = {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2}
    for f in comp["features"]:
        for key in ("x", "y", "w", "h"):
            if key in f:
                f[key] = f[key] * 1e6
        if "points" in f:
            f["points"] = [[round(v * 1e6, 9) for v in pt] for pt in f["points"]]
    tree["mesh"]["element_size"] = "0.1 um"
    code, _path, words = refused(tree, solves)
    assert code == "E-HETEROJUNCTION" and "(1 um, 1 um)" in words


def test_s6_an_engine_value_error_keeps_its_words(monkeypatch):
    import galerkin.semiconductor as engine

    def refuses(*args, **kwargs):
        raise ValueError("the mesh is not Delaunay for the box method: 3 semiconductor node(s)")
    monkeypatch.setattr(engine, "solve_drift_diffusion", refuses)
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(pn()), verbose=False)
    assert caught.value.code == "E-VALUE"
    assert "the mesh is not Delaunay for the box method: 3 semiconductor node(s)" in str(caught.value)


def test_h3_a_sweep_that_stops_names_its_points_and_returns_nothing(monkeypatch):
    """Amendment H3. The gate at 2 V stopped the first solver; the quasi-Fermi solver reaches it (the positive test
    below), so the trigger is now the engine limited to one Newton iteration on the ramp to point 2. (Until the
    engine ran a stopped sweep again without its predictor, the limit was set once point 1 had its result and then
    also held for the rerun's point 1.)"""
    import galerkin._drift_diffusion as dd
    import galerkin.semiconductor as engine

    ramp, limit = engine._ramp, dd.NEWTON_ITERATIONS

    def one_iteration_to_point_two(problem, state, start, target, method, step, index, count, predictor):
        monkeypatch.setattr(dd, "NEWTON_ITERATIONS", 1 if index == 1 else limit)
        return ramp(problem, state, start, target, method, step, index, count, predictor)

    monkeypatch.setattr(engine, "_ramp", one_iteration_to_point_two)
    tree = mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [0.5, 2.0])
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(tree), verbose=False)
    words = str(caught.value)
    print("H3:", words)
    assert caught.value.code == "E-SOLVE-STOPPED" and caught.value.path == "physics.dev.contacts"
    assert "bias point 2 of 2 (gate 2 V, body 0 V) did not converge" in words
    assert "the last point that did is point 1 (gate 0.5 V, body 0 V)" in words
    assert "No result is returned. The engine: bias step to point 2 of 2 did not converge" in words


def degenerate(accept=None):
    tree = strip(1e25, 1e22, volts=[0.0])
    if accept:
        tree["physics"]["dev"]["accept"] = {"W-DEGENERATE": accept}
    doc = Document.from_dict(tree)
    doc.validate()
    return [d for d in doc.diagnostics if d.code == "W-DEGENERATE"]


def test_s6_w_degenerate_at_1e25_and_accepting_it():
    found = degenerate()
    assert len(found) == 1 and found[0].path == "physics.dev.doping" and not found[0].acknowledged
    assert "1e+25 m^-3" in found[0].message and "silicon near 300 K" in found[0].message
    accepted = degenerate("a contact layer; the error is known")
    assert accepted[0].acknowledged == "a contact layer; the error is known"
    below = strip(9.99e24, 1e22, volts=[0.0])
    doc = Document.from_dict(below)
    doc.validate()
    assert not [d for d in doc.diagnostics if d.code == "W-DEGENERATE"]


def test_a_segment_that_is_a_whole_side_may_keep_the_side_s_name():
    from simcase.semiconductor2d import grid
    tree = partial_contact_diode()
    comp = tree["geometry"]["components"]["dev"]
    comp["features"].append({"name": "left_seg", "type": "segment", "points": [[0, 0], [0, 0.9]]})
    comp["boundary_tags"].append({"tag": "left", "select": {"boundary": {"feature": "left_seg"}}})
    g = grid(Document.from_dict(tree))
    assert g.spans["left"] == ("left", 0, len(g.y) - 1)


# ----------------------------------------------------------------------------- the gate's work-function reference

@pytest.mark.parametrize("body", ["p", "n"])
def test_the_flat_band_is_at_the_midgap_work_function_plus_the_bulk_potential(body):
    """A 1e17 cm^-3 body under a 10 nm oxide: with gate_work_function_from_midgap = phi_ms - psi_bulk for a
    textbook phi_ms of -0.3 V (p) or +0.3 V (n), the bands are flat (surface potential = bulk potential within
    1e-6 V) at V_g = phi_ms, that is at gate_work_function_from_midgap + psi_bulk."""
    ni, n_doping = 1e16, 1e23
    net = -n_doping if body == "p" else n_doping
    psi_bulk = k * 300.0 / e * math.asinh(net / (2 * ni))
    phi_ms = -0.3 if body == "p" else 0.3
    from_midgap = phi_ms - psi_bulk
    tree = mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [phi_ms], phi_ms=f"{from_midgap!r} V")
    if body == "n":
        tree["physics"]["dev"]["doping"] = {"background": doping(n_doping, 0), "near": doping(n_doping, 0)}
    result = run(Document.from_dict(tree), verbose=False)
    psi = result.sweep.results[0].electric_potential
    nodes = result.mesh.nodes
    surface = psi[np.isclose(nodes[:, 0], 1e-8, rtol=0, atol=1e-15)].mean()
    far = psi[np.isclose(nodes[:, 0], 1.01e-6, rtol=0, atol=1e-15)].mean()
    assert abs(surface - far) <= 1e-6, (body, surface - far)
    assert abs(far - psi_bulk) <= 1e-6


# ----------------------------------------------------------------------------- semiconductor meeting at a corner

def quarters(oxide_quarters):
    """0.1 x 0.1 um of n silicon with oxide rects in the given quarters ("tl", "br"), ohmic contacts on the lower
    half of the left side and the upper half of the right side."""
    boxes = {"tl": (0.0, 0.05), "br": (0.05, 0.0), "tr": (0.05, 0.05)}
    features = [{"name": f"oxide_{q}", "type": "rect", "x": boxes[q][0], "y": boxes[q][1], "w": 0.05, "h": 0.05,
                 "material": "sio2"} for q in oxide_quarters]
    features += [{"name": "left_seg", "type": "segment", "points": [[0, 0], [0, 0.05]]},
                 {"name": "right_seg", "type": "segment", "points": [[0.1, 0.05], [0.1, 0.1]]}]
    physics = {"recombination": [], "insulator_regions": [f"oxide_{q}" for q in oxide_quarters],
               "doping": {"background": doping(1e22, 0)},
               "contacts": {"a": {"type": "ohmic", "boundary": "left_pad", "voltage": "0.1 V"},
                            "b": {"type": "ohmic", "boundary": "right_pad", "voltage": "0 V"}}}
    return document({"xmin": 0, "xmax": 0.1, "ymin": 0, "ymax": 0.1}, features,
                    {"si": material(), "sio2": {"relative_permittivity": 3.9}}, physics, "0.01 um", unit="um",
                    tags=[{"tag": "left_pad", "select": {"boundary": {"feature": "left_seg"}}},
                          {"tag": "right_pad", "select": {"boundary": {"feature": "right_seg"}}}])


def test_semiconductor_cells_that_meet_only_at_a_corner_are_refused(solves):
    code, path, message = refused(quarters(["tl", "br"]), solves)
    assert (code, path) == ("E-CONTACT-MATERIAL", "physics.dev")
    assert "meet only at a corner" in message and "(0.05, 0.05)" in message.replace(" um", ""), message


def test_an_l_shaped_body_joined_across_edges_still_runs():
    result = run(Document.from_dict(quarters(["tl"])), verbose=False)
    assert abs(result.sweep.results[0].inward_current_per_depth["left_pad"]) > 0


def debye_warnings(tree):
    doc = Document.from_dict(tree)
    doc.validate()
    return [d for d in doc.diagnostics if d.code == "W-DEBYE-MESH"]


def debye_length(n, eps=11.7):
    return math.sqrt(eps * epsilon_0 * k * T / (e * e * n))


def test_s6_w_debye_mesh_on_a_grid_coarser_than_the_debye_length():
    # 1e22 m^-3: L_D = 40.9 nm; a 50 nm grid warns on both sides of the junction, naming the region, h and L_D
    assert 4.08e-8 < debye_length(1e22) < 4.09e-8
    found = debye_warnings(strip(1e22, 1e22, h=5e-8))
    assert [d.path for d in found] == ["mesh.element_size"] * 2 and not any(d.acknowledged for d in found)
    for d, region in zip(found, ("background", "n_side")):
        assert f"region {region!r}" in d.message and "spacing, 5e-08 m" in d.message
        assert f"L_D = sqrt(eps kT / (q^2 N)) = {debye_length(1e22):.4g} m" in d.message and "N = 1e+22" in d.message
    # 1e24 m^-3 on the n side only (L_D = 4.09 nm), its rect at 10 nm and the rest at 50 nm: two warnings, the n
    # side's at its own element size
    tree = strip(1e22, 1e24, h=5e-8)
    tree["geometry"]["components"]["dev"]["features"][0]["element_size"] = "1e-08 m"
    found = debye_warnings(tree)
    assert [d.path for d in found] == ["mesh.element_size", "geometry.components.dev.features[0].element_size"]
    assert "spacing, 1e-08 m" in found[1].message and f"{debye_length(1e24):.4g} m" in found[1].message
    # an erf profile: N is its largest |net| on the region's nodes
    tree = strip(1e22, 1e22, h=1e-8)
    del tree["physics"]["dev"]["doping"]
    tree["physics"]["dev"]["doping_profile"] = {"type": "erf_junction", "peak_net_concentration": "1e24 1/m^3",
                                                "junction": "1e-06 m", "transition_length": "1e-08 m", "axis": "x",
                                                "donors": "above"}
    found = debye_warnings(tree)
    assert len(found) == 2 and all("N = 1e+24 m^-3" in d.message for d in found)
    # acknowledged by accept
    tree = strip(1e22, 1e22, h=5e-8)
    tree["physics"]["dev"]["accept"] = {"W-DEBYE-MESH": "a coarse first look"}
    assert [d.acknowledged for d in debye_warnings(tree)] == ["a coarse first look"] * 2


def test_s6_no_w_debye_mesh_on_a_fine_grid_or_the_examples():
    assert not debye_warnings(strip(1e22, 1e22, h=1e-8))           # 10 nm against 40.9 nm
    assert not debye_warnings(strip(1e24, 1e24, h=4e-9))           # 4 nm against 4.09 nm
    for name in ("semiconductor_pn_diode", "semiconductor_mos_capacitor"):
        with open(f"examples/simcase/{name}.json", encoding="utf-8") as handle:
            assert not debye_warnings(json.load(handle)), name


def mos_example(surface_size=None):
    with open("examples/simcase/semiconductor_mos_capacitor.json", encoding="utf-8") as handle:
        tree = json.load(handle)
    if surface_size is not None:
        for f in tree["geometry"]["components"]["mos"]["features"]:
            if f["name"] == "surface":
                f["element_size"] = surface_size
    return tree


def solved_debye_warnings(tree):
    doc = Document.from_dict(tree)
    run(doc, verbose=False)
    return [d for d in doc.diagnostics if d.code == "W-DEBYE-MESH" and "the bias makes" in d.message]


@pytest.mark.slow
def test_w_debye_mesh_from_the_solved_density_on_the_shipped_mos_example():
    """The shipped MOS example's 20 nm surface layer of 0.5 nm cells resolves the accumulation layer at -1 V (ratio
    0.237, silent); with 10 nm cells there (the example before 2026-12-23) the solve adds one W-DEBYE-MESH at the
    surface rect's element size, naming bias point 1, and accept acknowledges it. Slow: two runs, about 40 s."""
    assert not solved_debye_warnings(mos_example())
    tree = mos_example("0.01 um")
    tree["physics"]["mos"]["accept"] = {"W-DEBYE-MESH": "a coarse first look"}
    found = solved_debye_warnings(tree)
    assert [d.acknowledged for d in found] == ["a coarse first look"]
    assert found[0].path == "geometry.components.mos.features[0].element_size"
    assert "first at bias point 1 of 4" in found[0].message


# ----------------------------------------------------------------------------- impact ionisation

#: van Overstraeten and de Man (1970), silicon, the holes' low-field range (test inputs, in the units they are
#: published in)
CHYNOWETH = {"electron_impact_ionisation_coefficient": "7.03e5 1/cm",
             "electron_impact_ionisation_critical_field": "1231 kV/cm",
             "hole_impact_ionisation_coefficient": "1.582e6 1/cm",
             "hole_impact_ionisation_critical_field": "2036 kV/cm"}


def ionising(regions=("background", "n_side"), **values):
    tree = pn(extra_material={**CHYNOWETH, **values})
    tree["physics"]["dev"]["impact_ionisation"] = list(regions)
    return tree


class _Called(Exception):
    pass


def engine_arguments(tree, monkeypatch):
    import galerkin.semiconductor as engine
    seen = {}

    def capture(*args, **kwargs):
        seen.update(kwargs)
        raise _Called
    monkeypatch.setattr(engine, "solve_drift_diffusion", capture)
    with pytest.raises((_Called, DocumentError)):
        run(Document.from_dict(tree), verbose=False)
    return seen


def test_impact_ionisation_reaches_the_engine_in_si_and_none_elsewhere(monkeypatch):
    got = engine_arguments(ionising(("n_side",)), monkeypatch)["impact_ionisation"]
    assert got["electron_a"] == {"background": 0.0, "n_side": pytest.approx(7.03e7)}
    assert got["hole_a"] == {"background": 0.0, "n_side": pytest.approx(1.582e8)}
    assert got["electron_b"]["n_side"] == pytest.approx(1.231e8) and got["hole_b"]["n_side"] == pytest.approx(2.036e8)
    assert got["electron_b"]["background"] > 0 and got["hole_b"]["background"] > 0   # not read where a = 0
    assert "impact_ionisation" not in engine_arguments(pn(), monkeypatch)            # absent: off


IONISATION_REFUSALS = {
    "unknown_region": (lambda: ionising(("n_side", "nowhere")), "E-SELECTION-UNKNOWN", "physics.dev.impact_ionisation[1]"),
    "insulator_region": (lambda: edit(edit(mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [0.0]),
                                           P + ["impact_ionisation"], ["oxide"]), M + ["si"], material()),
                         "E-UNREAD", "physics.dev.impact_ionisation[0]"),
    "missing_coefficient": (lambda: edit(ionising(), M + ["si", "hole_impact_ionisation_critical_field"], delete=True),
                            "E-KEY-MISSING", "materials.si.hole_impact_ionisation_critical_field"),
    "coefficients_unlisted": (lambda: pn(extra_material=CHYNOWETH), "E-UNREAD",
                              "materials.si.electron_impact_ionisation_coefficient"),
    "negative_a": (lambda: ionising(hole_impact_ionisation_coefficient="-1 1/cm"), "E-DOMAIN",
                   "materials.si.hole_impact_ionisation_coefficient"),
    "zero_b": (lambda: ionising(electron_impact_ionisation_critical_field="0 kV/cm"), "E-DOMAIN",
               "materials.si.electron_impact_ionisation_critical_field"),
    "field_in_v_per_cm": (lambda: ionising(electron_impact_ionisation_critical_field="1.231e6 V/cm"),
                          "E-UNIT-NOT-ACCEPTED", "materials.si.electron_impact_ionisation_critical_field"),
}


@pytest.mark.parametrize("case", list(IONISATION_REFUSALS))
def test_impact_ionisation_refusals_by_code_and_path_before_any_solve(case, solves):
    make, code, path = IONISATION_REFUSALS[case]
    got = refused(make(), solves)
    print(f"ionisation {case}: {got[0]} at {got[1]}: {got[2]}")
    assert got[:2] == (code, path)


def test_a_document_with_impact_ionisation_equals_the_api_by_sha256():
    """The pn strip at -1 V with ionisation on both sides, through a document and through the engine: the same bits."""
    tree = ionising()
    tree["physics"]["dev"]["contacts"]["anode"]["voltage"] = {"unit": "V", "values": [-1.0]}
    result = run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    mesh = layered_rectangle_mesh([1e-6, 2e-6], 1e-8, [100, 100], 1, region_names=["background", "n_side"])
    both = {"background": None, "n_side": None}
    table = {key: dict.fromkeys(both, value) for key, value in
             (("electron_a", 7.03e7), ("electron_b", 1.231e8), ("hole_a", 1.582e8), ("hole_b", 2.036e8))}
    sweep = solve_drift_diffusion(
        mesh, relative_permittivity=dict.fromkeys(both, 11.7), temperature=T,
        intrinsic_carrier_concentration=dict.fromkeys(both, 1e16), electron_mobility=dict.fromkeys(both, 0.14),
        hole_mobility=dict.fromkeys(both, 0.045), donor_concentration={"background": 0.0, "n_side": 1e22},
        acceptor_concentration={"background": 1e22, "n_side": 0.0}, ohmic_contacts={"left": [-1.0], "right": 0.0},
        method="newton", bias_step=0.05, impact_ionisation=table)
    assert digest(result) == api_digest(sweep, {"anode": "left", "cathode": "right"})


def test_w_avalanche_breakdown_is_late_and_can_be_accepted(monkeypatch):
    """The late code's plumbing: with the engine's limit lowered to 1 (any ionisation is above it) the run carries
    W-AVALANCHE-BREAKDOWN at physics.dev.impact_ionisation, naming the point; accept acknowledges it. The engine's
    own limit (1e3) and its predictions are galerkin's tests."""
    import galerkin.semiconductor as engine
    monkeypatch.setattr(engine, "BREAKDOWN_MULTIPLICATION", 1.0)
    tree = ionising()
    tree["physics"]["dev"]["contacts"]["anode"]["voltage"] = {"unit": "V", "values": [-1.0]}
    doc = Document.from_dict(copy.deepcopy(tree))
    run(doc, verbose=False)
    late = [d for d in doc.diagnostics if d.code == "W-AVALANCHE-BREAKDOWN"]
    assert len(late) == 1 and late[0].path == "physics.dev.impact_ionisation"
    assert "bias point 1 of 1 (anode -1 V, cathode 0 V) is past avalanche breakdown" in late[0].message
    assert "series resistance and space charge" in late[0].message and late[0].acknowledged is None
    tree["physics"]["dev"]["accept"] = {"W-AVALANCHE-BREAKDOWN": "a breakdown sweep, on purpose"}
    doc = Document.from_dict(tree)
    run(doc, verbose=False)
    late = [d for d in doc.diagnostics if d.code == "W-AVALANCHE-BREAKDOWN"]
    assert len(late) == 1 and late[0].acknowledged


def test_no_w_avalanche_breakdown_below_the_limit():
    tree = ionising()
    tree["physics"]["dev"]["contacts"]["anode"]["voltage"] = {"unit": "V", "values": [-1.0]}
    doc = Document.from_dict(tree)
    run(doc, verbose=False)
    assert not [d for d in doc.diagnostics if d.code == "W-AVALANCHE-BREAKDOWN"]


def test_w_avalanche_mesh_and_contact_are_late_codes(monkeypatch):
    """The two resolution checks reach the document as late codes at their paths: with the engine's limits moved so
    that the pn strip at -1 V trips both, W-AVALANCHE-MESH at mesh.element_size and W-AVALANCHE-CONTACT at the
    contacts, each once."""
    import galerkin.semiconductor as engine
    monkeypatch.setattr(engine, "IONISATION_CELLS_LIMIT", float("inf"))
    monkeypatch.setattr(engine, "CONTACT_IONISATION_LIMIT", -1.0)
    tree = ionising()
    tree["physics"]["dev"]["contacts"]["anode"]["voltage"] = {"unit": "V", "values": [-1.0]}
    doc = Document.from_dict(tree)
    run(doc, verbose=False)
    codes = [(d.code, d.path) for d in doc.diagnostics if d.code.startswith("W-AVALANCHE")]
    assert ("W-AVALANCHE-MESH", "mesh.element_size") in codes and ("W-AVALANCHE-CONTACT", "physics.dev.contacts") in codes
    assert len(codes) == 2


def test_strict_stops_on_the_avalanche_warnings_unless_they_are_accepted(tmp_path, capsys, monkeypatch):
    """The review's item 2: --strict exits 3 on W-AVALANCHE-BREAKDOWN (here raised with the engine's limit lowered,
    so that a cheap run passes it), and 0 once the document accepts it. The kind's own late diagnostic, under the
    general rule of --strict for any warning found after the check."""
    import galerkin.semiconductor as engine
    from simcase.cli import main
    monkeypatch.setattr(engine, "BREAKDOWN_MULTIPLICATION", 1.0)
    tree = ionising()
    tree["physics"]["dev"]["contacts"]["anode"]["voltage"] = {"unit": "V", "values": [-1.0]}
    for name, code in (("plain", 3), ("accepted", 0)):
        if name == "accepted":
            tree["physics"]["dev"]["accept"] = {"W-AVALANCHE-BREAKDOWN": "a breakdown sweep, on purpose"}
        (tmp_path / f"{name}.json").write_text(json.dumps(tree), encoding="utf-8")
        assert main(["run", "--strict", str(tmp_path / f"{name}.json"), "--out", str(tmp_path / name)]) == code
        assert ("W-AVALANCHE-BREAKDOWN" in capsys.readouterr().err) == (code == 3)


def test_impact_ionisation_with_a_gate_is_refused_before_the_solve(solves):
    """The review's blocking finding: the generation takes alpha at |E|, which under a gate is the oxide's field
    across the channel, so the document refuses the two together (E-CONTRACT at impact_ionisation) and says why."""
    tree = mos("1e-09 m", "2e-09 m", "1.6e-08 m", 1e-9, [0.5])
    tree["materials"]["si"].update(CHYNOWETH)
    tree["physics"]["dev"]["impact_ionisation"] = ["near"]
    code, path, words = refused(tree, solves)
    assert (code, path) == ("E-CONTRACT", "physics.dev.impact_ionisation")
    assert "['gate']" in words and "not available with gates" in words and "perpendicular to the channel" in words


def corner_document(volts, cell="4e-08 m", collar=None, extra_features=(), extra_doping=None, size=4e-6):
    """R4's square corner as a document: a p+ rect (1e24 m^-3) of 1 um in the corner of a 4 um square of n (3e22),
    the anode on the left half-side of the p+ rect, the cathode on the right side (two contacts may not share a grid
    node, so not R4's contacts: these documents need an ionising corner, not R4's numbers). ``collar``:
    a cell size for the 0.3 um round the corner (n rects beside the p+ one, so the corner's cells are that size)."""
    um = 1e-6
    si = material(electron_lifetime="1e-07 s", hole_lifetime="1e-07 s", **CHYNOWETH)
    features = [{"name": "pplus", "type": "rect", "x": 0, "y": 0, "w": um, "h": um, "material": "si",
                 **({"element_size": collar} if collar else {})}]
    table = {"background": doping_n(3e22), "pplus": doping(0, 1e24)}
    if collar:
        features += [{"name": "collar_right", "type": "rect", "x": um, "y": 0, "w": 0.3 * um, "h": 1.3 * um,
                      "material": "si", "element_size": collar},
                     {"name": "collar_top", "type": "rect", "x": 0, "y": um, "w": um, "h": 0.3 * um, "material": "si",
                      "element_size": collar}]
        table.update(collar_right=doping_n(3e22), collar_top=doping_n(3e22))
    features += list(extra_features)
    table.update(extra_doping or {})
    features += [{"name": "left_half", "type": "segment", "points": [[0, 0], [0, 0.5 * um]]}]
    tags = [{"tag": "anode_left", "select": {"boundary": {"feature": "left_half"}}}]
    anode = {"unit": "V", "values": list(volts)}
    physics = {"recombination": ["srh"], "bias_step": "1 V", "doping": table,
               "impact_ionisation": [f["name"] for f in features if f["type"] == "rect"] + ["background"],
               "contacts": {"anode": {"type": "ohmic", "boundary": "anode_left", "voltage": anode},
                            "cathode": {"type": "ohmic", "boundary": "right", "voltage": "0 V"}}}
    return document({"xmin": 0, "xmax": size, "ymin": 0, "ymax": size}, features, {"si": si}, physics, cell, tags=tags)


def doping_n(n):
    return doping(n, 0)


def corners_of(tree):
    """The junction corners of a document's grid (no solve), as (x, y) in um."""
    doc = Document.from_dict(tree)
    mesh, g = kind.semiconductor2d_mesh(doc)
    regions, insulators, _semis = kind._regions(doc)
    net = kind._cell_net_doping(doc, g, kind.solver_arguments(doc, mesh))
    codes = {g.names.index(r) for r in insulators}
    return sorted((round(g.x[i] * 1e6, 6), round(g.y[j] * 1e6, 6)) for j, i in kind.junction_corners(g, net, codes))


def test_k2_junction_corners_by_shape():
    """K2's shapes: the square corner has one corner; a p+ rect over the full width, two rects that together form a
    straight edge, a corner whose cells include an insulator, and corners on the outer border have none. The mirror
    image (n+ into p) has the same corner, and so has a corner whose other cells are undoped (D1: the port tested the
    donor sign alone, so a p+ rect in an undoped collar had none)."""
    um = 1e-6
    assert corners_of(corner_document([-1.0], cell="2e-07 m")) == [(1.0, 1.0)]
    wide = corner_document([-1.0], cell="2e-07 m")
    wide["geometry"]["components"]["dev"]["features"][0]["w"] = 4 * um          # p+ over the full width
    assert corners_of(wide) == []
    joined = corner_document([-1.0], cell="2e-07 m", extra_features=[
        {"name": "pplus_2", "type": "rect", "x": um, "y": 0, "w": um, "h": um, "material": "si"}],
        extra_doping={"pplus_2": doping(0, 1e24)})
    assert corners_of(joined) == [(2.0, 1.0)]                                    # (1, 1) is a straight edge now
    oxide = corner_document([-1.0], cell="2e-07 m", extra_features=[
        {"name": "oxide", "type": "rect", "x": um, "y": um, "w": 0.4 * um, "h": 0.4 * um, "material": "sio2"}])
    oxide["materials"]["sio2"] = {"relative_permittivity": 3.9}
    oxide["physics"]["dev"]["insulator_regions"] = ["oxide"]
    oxide["physics"]["dev"]["impact_ionisation"].remove("oxide")
    assert corners_of(oxide) == []
    mirror = corner_document([1.0], cell="2e-07 m", extra_doping={"background": doping(0, 3e22),
                                                                   "pplus": doping(1e24, 0)})
    assert corners_of(mirror) == [(1.0, 1.0)]
    for heavy in (doping(0, 1e24), doping(1e24, 0)):
        undoped = corner_document([-1.0], cell="2e-07 m", collar="2e-07 m",
                                  extra_doping={"pplus": heavy, "collar_right": doping(0, 0),
                                                "collar_top": doping(0, 0)})
        assert (1.0, 1.0) in corners_of(undoped)


def test_a_document_without_impact_ionisation_never_reaches_the_corner_check(monkeypatch):
    """corner_finding returns None without the ionisation table (the check runs only after a finished sweep of a
    document that lists impact_ionisation); the injection: with a table, the same grid's corner is found."""
    tree = corner_document([-1.0], cell="2e-07 m")
    doc = Document.from_dict(tree)
    mesh, _g = kind.semiconductor2d_mesh(doc)
    args = kind.solver_arguments(doc, mesh)
    assert args.get("impact_ionisation")
    assert kind.corner_finding(doc, None, {k: v for k, v in args.items() if k != "impact_ionisation"}, mesh) is None
    assert kind.junction_corners(*_corner_inputs(doc, mesh, args))


def _corner_inputs(doc, mesh, args):
    g = kind.grid(doc)
    _regions, insulators, _semis = kind._regions(doc)
    return g, kind._cell_net_doping(doc, g, args), {g.names.index(r) for r in insulators if r in g.names}


def corner_run(volts, cell="1e-07 m", **kwargs):
    doc = Document.from_dict(corner_document(volts, cell=cell, **kwargs))
    return run(doc, verbose=False)


@pytest.mark.slow
def test_k2_no_multiplication_and_ionisation_off_are_silent_and_the_injection_is_not():
    """K2: the corner at -5 V (multiplication estimate below 1.1) and the same document without impact ionisation are
    silent. Injection: without the ionising condition the corner at -5 V would be reported."""
    low = corner_run([-5.0], size=2e-6)
    assert low.sweep.results[0].solver["multiplication_estimate"] < 1.1
    assert kind.corner_finding(low.doc, low.sweep, low.solver_arguments, low.mesh) is None
    assert not [d for d in low.doc.diagnostics if "SHARP-CORNER" in d.code]
    real = (kind.CORNER_MULTIPLICATION, kind.CORNER_ALPHA_SHARE)
    kind.CORNER_MULTIPLICATION, kind.CORNER_ALPHA_SHARE = 0.0, 0.0
    try:
        assert kind.corner_finding(low.doc, low.sweep, low.solver_arguments, low.mesh) is not None
    finally:
        kind.CORNER_MULTIPLICATION, kind.CORNER_ALPHA_SHARE = real
    tree = corner_document([-5.0], cell="1e-07 m", size=2e-6)
    tree["physics"]["dev"]["impact_ionisation"] = []
    for key in CHYNOWETH:
        del tree["materials"]["si"][key]
    off = run(Document.from_dict(tree), verbose=False)
    assert kind.corner_finding(off.doc, off.sweep, off.solver_arguments, off.mesh) is None


@pytest.mark.slow
def test_k1_k3_the_coarse_corner_warns_once_strict_and_accept(tmp_path, capsys, monkeypatch):
    """The cheapest case of K1 and K3 (K1 itself, at 40 nm, is in the study): at 100 nm cells (the lighter side's
    Debye length 23.6 nm) the corner gives W- once, at its first ionising point; --strict exits 3 on it, and accepted
    it is acknowledged. Injection: with the Debye comparison reversed it gives I-. K2: a corner whose alpha is below
    half of the device's largest (the peak put elsewhere) is silent."""
    from simcase.cli import main
    from simcase.diagnostics import unacknowledged_warnings
    coarse = {"W-AVALANCHE-MESH": "coarse on purpose", "W-DEBYE-MESH": "coarse on purpose"}
    tree = corner_document([-14.0, -15.0], cell="1e-07 m", size=2e-6)
    tree["physics"]["dev"]["accept"] = coarse
    (tmp_path / "plain.json").write_text(json.dumps(tree), encoding="utf-8")
    assert main(["run", "--strict", str(tmp_path / "plain.json"), "--out", str(tmp_path / "plain")]) == 3
    capsys.readouterr()
    summary = json.loads((tmp_path / "plain" / "summary.json").read_text(encoding="utf-8"))
    found = [d for d in summary["diagnostics"] if d["code"] == "W-AVALANCHE-SHARP-CORNER"]
    assert len(found) == 1 and "bias point 1 of 2" in found[0]["message"]
    assert "Debye length of its lighter side is 2.36e-08 m (net doping 3e+22 m^-3, at least 2 ni, of region 'background'" in \
        found[0]["message"]
    tree["physics"]["dev"]["accept"] = {**coarse, "W-AVALANCHE-SHARP-CORNER": "a sharp corner on purpose"}
    r = run(Document.from_dict(tree), verbose=False)
    assert [d.code for d in r.doc.diagnostics].count("W-AVALANCHE-SHARP-CORNER") == 1
    assert not unacknowledged_warnings(r.doc.diagnostics)
    monkeypatch.setattr(kind, "cells_beyond_debye", lambda cell, debye: cell < debye)
    assert kind.corner_finding(r.doc, r.sweep, r.solver_arguments, r.mesh)["code"] == "I-AVALANCHE-SHARP-CORNER"
    monkeypatch.undo()
    real = kind._element_alpha

    def peak_elsewhere(mesh, psi, table, semis):
        alpha = real(mesh, psi, table, semis).copy()
        alpha[-1] = 10 * alpha.max()                                            # a far element (the top-right cell)
        return alpha
    monkeypatch.setattr(kind, "_element_alpha", peak_elsewhere)
    assert kind.corner_finding(r.doc, r.sweep, r.solver_arguments, r.mesh) is None




def test_k2_a_staircase_has_a_corner_at_each_step_and_its_words_claim_no_rounding():
    """K2: a junction drawn as three steps of p+ rects has a corner at each step (convex and concave); the I- words
    of more than one counted corner say the value is of the steps, not that a real corner is rounded (the builder,
    on a finding as corner_finding gives it)."""
    um = 1e-6
    steps = [{"name": f"step_{k}", "type": "rect", "x": 0, "y": 0, "w": (k + 1) * 0.4 * um, "h": (3 - k) * 0.4 * um,
              "material": "si"} for k in range(1, 3)]
    tree = corner_document([-1.0], cell="2e-07 m", extra_features=steps,
                           extra_doping={s["name"]: doping(0, 1e24) for s in steps})
    tree["geometry"]["components"]["dev"]["features"][0].update(w=0.4 * um, h=1.2 * um)
    assert corners_of(tree) == [(0.4, 0.8), (0.4, 1.2), (0.8, 0.4), (0.8, 0.8), (1.2, 0.4)]
    found = {"code": "I-AVALANCHE-SHARP-CORNER", "point": 0, "corner": (0.8e-6, 0.8e-6), "share": 1.0, "estimate": 1.5,
             "cell": 1e-8, "debye": 2.4e-8, "net_doping": 3e22, "region": "background", "undoped": False, "counted": 5}
    words = kind.corner_words(found, "anode -15 V", 1)
    assert "5 corners of the doping ionise" in words and "steps of a rounding drawn with rects" in words
    assert "rounded, and its breakdown voltage is higher" not in words
    one = kind.corner_words({**found, "counted": 1}, "anode -15 V", 1)
    assert "A real junction corner is rounded" in one
    undoped = kind.corner_words({**found, "counted": 1, "undoped": True}, "anode -15 V", 1)
    assert "were not judged: its lighter side is undoped" in undoped and "rounded" not in undoped


def test_a_check_that_fails_gives_w_corner_unchecked_and_keeps_the_run(monkeypatch):
    """The corner check never loses a run: an error inside it (injected) gives W-AVALANCHE-CORNER-UNCHECKED naming
    the error, and the run's results are those of the run without the check."""
    tree = corner_document([-1.0], cell="2e-07 m")
    plain = run(Document.from_dict(copy.deepcopy(tree)), verbose=False)

    def broken(*_args):
        raise ValueError("injected")
    monkeypatch.setattr(kind, "corner_finding", broken)
    r = run(Document.from_dict(tree), verbose=False)
    found = [d for d in r.doc.diagnostics if d.code == "W-AVALANCHE-CORNER-UNCHECKED"]
    assert len(found) == 1 and "ValueError: injected" in found[0].message
    assert found[0].path == "physics.dev.impact_ionisation"
    assert np.array_equal(r.sweep.results[0].electric_potential, plain.sweep.results[0].electric_potential)


def undoped_collar_document(volts, heavy_sign, cell="1e-07 m"):
    """D1: a heavy rect (1e24; n+ for heavy_sign > 0, else p+) of 1 um in the corner of a 2 um square, a 0.3 um
    undoped collar round it, the opposite type (3e22) beyond; the lighter side of its corner is undoped."""
    heavy = doping(1e24, 0) if heavy_sign > 0 else doping(0, 1e24)
    light = doping(0, 3e22) if heavy_sign > 0 else doping_n(3e22)
    tree = corner_document(volts, cell=cell, collar=cell, size=2e-6,
                           extra_doping={"pplus": heavy, "background": light, "collar_right": doping(0, 0),
                                         "collar_top": doping(0, 0)})
    tree["physics"]["dev"]["accept"] = {"W-AVALANCHE-MESH": "coarse on purpose", "W-DEBYE-MESH": "coarse on purpose",
                                        "W-AVALANCHE-CONTACT": "a small square on purpose"}
    return tree


@pytest.mark.slow
def test_d1_an_undoped_lighter_side_finishes_the_run_alike_for_either_sign():
    """D1 (the port divided by the undoped side's zero density and lost the run; its mirror image had no corner):
    both signs finish with I- at the heavy corner, naming the density 2 ni and saying the cells were not judged."""
    found = {}
    for sign, volts in ((+1, [15.0]), (-1, [-15.0])):
        r = run(Document.from_dict(undoped_collar_document(volts, sign)), verbose=False)
        assert r.sweep.results[0].solver["multiplication_estimate"] >= kind.CORNER_MULTIPLICATION
        words = [d.message for d in r.doc.diagnostics if "SHARP-CORNER" in d.code]
        found[sign] = [d.code for d in r.doc.diagnostics if "CORNER" in d.code]
        assert len(words) == 1 and "net doping 2e+16 m^-3, at least 2 ni" in words[0]
        assert "not judged: its lighter side is undoped" in words[0]
    assert found[+1] == found[-1] == ["I-AVALANCHE-SHARP-CORNER"]


def two_corner_document(volts, cell="1e-07 m", fine="2e-08 m"):
    """D2: a p+ rect (1e24) from x = 1 to 3 um, y 0 to 1 um, in n (3e22), a 4 x 2 um domain: corners at (1, 1) and
    (3, 1), with ``fine`` cells in a 0.6 um box round (1, 1) only. Anode under the rect, cathode on top."""
    um = 1e-6
    si = material(electron_lifetime="1e-07 s", hole_lifetime="1e-07 s", **CHYNOWETH)
    features = [{"name": "pplus", "type": "rect", "x": um, "y": 0, "w": 2 * um, "h": um, "material": "si"}]
    table = {"background": doping_n(3e22), "pplus": doping(0, 1e24)}
    for name, x0, y0, inside in (("box_lb", 0.7, 0.7, False), ("box_rb", 1.0, 0.7, True), ("box_lt", 0.7, 1.0, False),
                                 ("box_rt", 1.0, 1.0, False)):
        features.append({"name": name, "type": "rect", "x": x0 * um, "y": y0 * um, "w": 0.3 * um, "h": 0.3 * um,
                         "material": "si", "element_size": fine})
        table[name] = doping(0, 1e24) if inside else doping_n(3e22)
    features.append({"name": "pad", "type": "segment", "points": [[1.5 * um, 0], [2.5 * um, 0]]})
    physics = {"recombination": ["srh"], "bias_step": "1 V", "doping": table,
               "impact_ionisation": [f["name"] for f in features if f["type"] == "rect"] + ["background"],
               "accept": {"W-AVALANCHE-MESH": "coarse on purpose", "W-DEBYE-MESH": "coarse on purpose"},
               "contacts": {"anode": {"type": "ohmic", "boundary": "pad_tag", "voltage": {"unit": "V",
                                                                                          "values": list(volts)}},
                            "cathode": {"type": "ohmic", "boundary": "top", "voltage": "0 V"}}}
    return document({"xmin": 0, "xmax": 4 * um, "ymin": 0, "ymax": 2 * um}, features, {"si": si}, physics, cell,
                    tags=[{"tag": "pad_tag", "select": {"boundary": {"feature": "pad"}}}])


@pytest.mark.slow
def test_d2_a_refined_corner_does_not_hide_a_coarse_one():
    """D2 (the port took the one corner of the largest share, so the refined (1, 1) gave I- and hid (3, 1)): W-
    names the coarse corner (3, 1). Injection: with the coarse corner's share rule taken away (its cells never
    beyond the Debye length), the refined corner's I- comes back."""
    r = run(Document.from_dict(two_corner_document([-15.0])), verbose=False)
    found = kind.corner_finding(r.doc, r.sweep, r.solver_arguments, r.mesh)
    assert found["code"] == "W-AVALANCHE-SHARP-CORNER" and found["corner"] == pytest.approx((3e-6, 1e-6))
    assert [d.code for d in r.doc.diagnostics if "CORNER" in d.code] == ["W-AVALANCHE-SHARP-CORNER"]
    real = kind.cells_beyond_debye
    kind.cells_beyond_debye = lambda cell, debye: False
    try:
        assert kind.corner_finding(r.doc, r.sweep, r.solver_arguments, r.mesh)["code"] == "I-AVALANCHE-SHARP-CORNER"
    finally:
        kind.cells_beyond_debye = real


@pytest.mark.slow
def test_k1b_fine_cells_round_the_corner_give_i_only():
    """K1b's cheapest case: 20 nm cells round the corner (below its lighter side's Debye length, 23.6 nm) give I-
    alone; with the comparison reversed, W-."""
    um = 1e-6
    box = [{"name": name, "type": "rect", "x": x0 * um, "y": y0 * um, "w": 0.3 * um, "h": 0.3 * um, "material": "si",
            "element_size": "2e-08 m"} for name, x0, y0 in (("box_lb", 0.7, 0.7), ("box_rb", 1.0, 0.7),
                                                            ("box_lt", 0.7, 1.0), ("box_rt", 1.0, 1.0))]
    tree = corner_document([-15.0], cell="1e-07 m", size=2e-6, extra_features=box,
                           extra_doping={"box_lb": doping(0, 1e24), "box_rb": doping_n(3e22),
                                         "box_lt": doping_n(3e22), "box_rt": doping_n(3e22)})
    r = run(Document.from_dict(tree), verbose=False)
    codes = [d.code for d in r.doc.diagnostics if "CORNER" in d.code]
    found = kind.corner_finding(r.doc, r.sweep, r.solver_arguments, r.mesh)
    assert codes == ["I-AVALANCHE-SHARP-CORNER"] and found["cell"] < found["debye"]
    real = kind.cells_beyond_debye
    kind.cells_beyond_debye = lambda cell, debye: cell < debye
    try:
        assert kind.corner_finding(r.doc, r.sweep, r.solver_arguments, r.mesh)["code"] == "W-AVALANCHE-SHARP-CORNER"
    finally:
        kind.cells_beyond_debye = real
