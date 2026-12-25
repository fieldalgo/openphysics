# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.phase_change3d``: the criteria K1-K10 of docs/packages/simcase/thermal_phase_change3d.md#validation.

- K1: the kind's arrays against ``solve_phase_change_heat_3d`` called directly on the same nodes and tetrahedra, with
  the boundary faces found from the coordinates (planes) and every input written out here: bit for bit. A two-region
  document (a melting core in an inert block, ``build_mesh3d`` route) with a prescribed face (one value per study
  time), convection, radiation, a flux and a source; and an inert consistent-mass run.
- K2: an insulated box, one melting material, a uniform source: the closed form H(t) = H0 + Q t and the inverse
  enthalpy graph, written here (isothermal and a 1 K range).
- K3: the two-phase Neumann problem on a bar (similarity solution with erf/erfc, lambda by brentq), written here.
  (a) fast, n = 64; (b), (c), (e) slow at n = 128; (f) slow, the same bar as a box on the build_mesh3d route.
- K4: the heat balance from the saved rates over K1, K2 and K3 (a).
- K5: the regions of K1. K6: the CLI run of K1 and its saved files. K7: the refusals, in Python and on the command
  line. K8: the warnings.
- K9: the slot table. K10: the engine's bound warning as W-PHASE-BOUNDS, the summary's temperature_bounds and
  --strict.
- K16: I-PHASE-NOT-REACHED. K17: the heat-step share S and its note I-PHASE-HEAT-STEP.
- K11: no W-PHASE-STEP in this kind. K12: heat_gained. K13: melted_share. K14: I-PHASE-CONDUCTION-ONLY. The user-pass
  documents they read are in tests/simcase/phase_change3d_documents/ (a wax cube heated on one face, a long store with
  hour steps, a constant wall unlike the start, a wall at the wax's melting point on aluminium, a tiny first step).

Registered, not met (slow; computed, printed and recorded with record_property, not asserted at the registered
thresholds; each test asserts what was measured instead):
- K3 (b), (c) and (e): their bar at n = 128 with the registered 151 study times holds
  151 x (10,449 + 3 x 49,152) = 23,843,655 saved values, over the kind's registered limit of 20,000,000 (the heat flux
  is counted), so the kind refuses it before the solve.
- K10 (a)'s count: the engine's case W6, rebuilt on the extrude route, warns on both sides on the kind's mesh (upper,
  28.48 K above; lower, 5.9e-3 K below), not once.
"""
from __future__ import annotations

import copy
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import erf, erfc

import simcase
from simcase import Document, DocumentError, run
from simcase.phase_change3d import MAXIMUM_VALUES

PHYSICS = "thermal.phase_change3d"


def _times(values):
    return {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in values]}}


def _relative(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    scale = float(np.max(np.abs(b)))
    if scale == 0.0:
        return 0.0 if float(np.max(np.abs(a), initial=0.0)) == 0.0 else math.inf
    return float(np.max(np.abs(a - b))) / scale


def _refusal(data, at_run=False):
    with pytest.raises(DocumentError) as err:
        doc = Document.from_dict(copy.deepcopy(data))
        doc.validate()
        if at_run:
            run(doc, verbose=False)
    return err.value.code, err.value.path, str(err.value)


# ============================================================================= K1: two regions, build_mesh3d route

K1_TIMES = [0, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200]
#: the prescribed x0 face: a distinct value at every study time, starting at the block's initial temperature
K1_WALL = [305.0 + 3.0 * i + 0.25 * i * i for i in range(len(K1_TIMES))]
K1_START = {"background": 305.0, "core": 300.0}
K1_BLOCK = {"thermal_conductivity": 20.0, "volumetric_heat_capacity": 2.4e6}
K1_PCM = {"thermal_conductivity": {"solid": 0.4, "liquid": 0.2},
          "volumetric_heat_capacity": {"solid": 1.8e6, "liquid": 2.2e6},
          "volumetric_latent_heat": 1.5e8, "solidus_temperature": 310.0, "liquidus_temperature": 310.0}
K1_SOURCE = 2.0e5
K1_FLUX = {"y0": 2.0e4}
K1_CONVECTION = {"x1": (50.0, 290.0)}
K1_RADIATION = {"z1": (0.8, 280.0)}
#: the planes of the 10 mm cube's faces (m)
PLANES = {"x0": (0, 0.0), "x1": (0, 0.01), "y0": (1, 0.0), "y1": (1, 0.01), "z0": (2, 0.0), "z1": (2, 0.01)}


def k1_data(consistent=False):
    """The K1 document; ``consistent``: both regions inert, mass consistent (the run added to K1 for injection 10)."""
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
            "background": {"material": "block"},
            "features": [{"name": "core", "type": "box", "xmin": 3, "xmax": 7, "ymin": 3, "ymax": 7, "zmin": 3,
                          "zmax": 7, "material": "core_inert" if consistent else "pcm"}]}
    pcm = {"source": "illustrative values for the test (not a material)", "phase_change": {
        "solid": {"thermal_conductivity": "0.4 W/(m K)", "volumetric_heat_capacity": "1.8e6 J/(m^3 K)"},
        "liquid": {"thermal_conductivity": "0.2 W/(m K)", "volumetric_heat_capacity": "2.2e6 J/(m^3 K)"},
        "volumetric_latent_heat": "1.5e8 J/m^3", "melting_temperature": "310 K"}}
    materials = {"block": {"thermal_conductivity": "20 W/(m K)", "volumetric_heat_capacity": "2.4e6 J/(m^3 K)"}}
    if consistent:
        materials["core_inert"] = {"thermal_conductivity": "0.4 W/(m K)", "volumetric_heat_capacity": "1.8e6 J/(m^3 K)"}
    else:
        materials["pcm"] = pcm
    physics = {"type": PHYSICS, "initial_temperature": {"background": "305 K", "core": "300 K"},
               "prescribed_temperature": {"x0": {"unit": "K", "values": list(K1_WALL)}},
               "convection": {"x1": {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "290 K"}},
               "radiation": {"z1": {"emissivity": 0.8, "ambient_temperature": "280 K"}},
               "inward_heat_flux": {"y0": "2e4 W/m^2"},
               "heat_source_density": "2e5 W/m^3"}
    if consistent:
        physics["mass"] = "consistent"
    return {"openphysics": "0.3", "name": "k1_core_in_block", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": materials, "physics": {"pc": physics}, "study": _times(K1_TIMES),
            "mesh": {"element_size": "2 mm"}}


_RUNS = {}


def solved(key, make):
    """One run per case and process (the criteria read the same runs)."""
    if key not in _RUNS:
        _RUNS[key] = run(Document.from_dict(make()), verbose=False)
    return _RUNS[key]


def k1_result(consistent=False):
    return solved(("k1", consistent), lambda: k1_data(consistent))


def exterior_faces(nodes, tets):
    """The exterior triangles of a tetrahedron mesh, wound outward, each rotated to start at its smallest node, rows
    in increasing order (independent of simcase and galerkin)."""
    local = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))
    faces = np.concatenate([tets[:, list(f)] for f in local])
    opposite = np.concatenate([tets[:, k] for k in range(4)])
    key = np.sort(faces, axis=1)
    _, first, counts = np.unique(key, axis=0, return_index=True, return_counts=True)
    keep = first[counts == 1]
    faces, opposite = faces[keep], opposite[keep]
    a, b, c = (nodes[faces[:, i]] for i in range(3))
    inward = np.einsum("ij,ij->i", np.cross(b - a, c - a), nodes[opposite] - a) > 0
    faces[inward] = faces[inward][:, [0, 2, 1]]
    shift = np.argmin(faces, axis=1)
    faces = np.take_along_axis(faces, (shift[:, None] + np.arange(3)[None, :]) % 3, axis=1)
    return faces[np.lexsort(faces.T[::-1])]


def plane_faces(nodes, faces):
    """``{tag: faces}`` by the plane all three nodes lie on (each exterior face on exactly one)."""
    out = {}
    hit = np.zeros(len(faces), dtype=int)
    for tag, (axis, value) in PLANES.items():
        on = np.all(np.abs(nodes[faces][:, :, axis] - value) <= 1e-12, axis=1)
        hit += on
        out[tag] = faces[on]
    assert np.all(hit == 1), "an exterior face lies on no plane or on two"
    return out


def _lookup(values):
    table = dict(zip(map(float, K1_TIMES), values))
    return lambda t: table[float(t)]


def k1_direct(result, consistent=False):
    """``solve_phase_change_heat_3d`` on the kind's nodes and tetrahedra, every input written here."""
    from galerkin.mesh3d import Mesh3D
    from galerkin.phase_change3d import solve_phase_change_heat_3d
    nodes = np.array(result.mesh.nodes, dtype=float)
    tets = np.array(result.mesh.tets, dtype=int)
    regions = np.array(result.mesh.regions, dtype=int)
    names = list(result.mesh.region_names)
    tags = plane_faces(nodes, exterior_faces(nodes, tets))
    mesh = Mesh3D(nodes, tets, regions=regions, region_names=names, tagged_faces=tags)
    wall = np.flatnonzero(np.abs(nodes[:, 0]) <= 1e-12)
    callback = _lookup(K1_WALL)
    core = {"thermal_conductivity": 0.4, "volumetric_heat_capacity": 1.8e6} if consistent else copy.deepcopy(K1_PCM)
    materials = {"background": dict(K1_BLOCK), "core": core}
    solution = solve_phase_change_heat_3d(
        mesh, regions={r: materials[r] for r in names}, time=np.array(K1_TIMES, dtype=float),
        initial_temperature={r: K1_START[r] for r in names},
        prescribed_temperature={int(n): callback for n in wall}, heat_source_density=K1_SOURCE,
        inward_heat_flux=dict(K1_FLUX), convection=dict(K1_CONVECTION), radiation=dict(K1_RADIATION),
        lumped_mass=not consistent)
    return mesh, tags, solution


def direct_arrays(mesh, s):
    out = {"node_coordinates": np.asarray(mesh.nodes, dtype=float), "tetrahedra": np.asarray(mesh.tets, dtype=np.int64),
           "tetrahedron_regions": np.asarray(mesh.regions, dtype=np.int64), "time": s.time,
           "temperature": s.temperature, "liquid_fraction": s.liquid_fraction,
           "volumetric_enthalpy": s.volumetric_enthalpy,
           "heat_flux": np.stack([s.heat_flux(i) for i in range(len(s.time))])}
    for k in ("generated_heat_rate", "reaction_heat_rate", "residual_heat_rate", "heat_storage_rate",
              "outward_prescribed_heat_rate", "outward_convective_heat_rate", "outward_radiative_heat_rate"):
        out[k] = getattr(s, k)
    out.update(heat_rate_imbalance=s.heat_imbalance, heat_rate_magnitude=s.heat_rate_magnitude,
               iteration_count=s.iteration_count, linear_iterations=s.linear_iterations,
               inexact_directions=s.inexact_directions, stored_heat=s.stored_heat, latent_heat=s.latent_heat,
               sensible_heat=s.sensible_heat, melted_volume=s.melted_volume)
    return out


@pytest.mark.parametrize("consistent", [False, True], ids=["two-regions-lumped", "inert-consistent"])
def test_k1_the_kind_equals_the_engine_called_directly_bit_for_bit(consistent):
    result = k1_result(consistent)
    mesh, tags, solution = k1_direct(result, consistent)
    for tag, (axis, value) in PLANES.items():           # the kind's faces are the faces of the planes
        theirs = np.asarray(result.mesh.tagged_faces[tag])
        assert np.all(np.abs(result.mesh.nodes[theirs][:, :, axis] - value) <= 1e-12), tag
        assert np.array_equal(theirs, tags[tag]), tag
    kind, direct = result.arrays(), direct_arrays(mesh, solution)
    assert list(kind) == list(direct)
    unequal = [k for k in kind if not (kind[k].dtype == np.asarray(direct[k]).astype(kind[k].dtype).dtype
                                       and kind[k].shape == np.shape(direct[k])
                                       and np.array_equal(kind[k], direct[k]))]
    print(f"K1 {'inert consistent' if consistent else 'two regions'}: {len(kind)} arrays, {mesh.num_nodes} nodes, "
          f"{mesh.num_tets} tetrahedra; unequal: {unequal}; mass {result.summary()['mass']}")
    assert unequal == []
    assert result.summary()["mass"] == ("consistent" if consistent else "lumped")
    if not consistent:
        latent = kind["latent_heat"][-1]
        volumes = [result.summary()["regions"][r]["volume"]["value"] for r in result.mesh.region_names]
        print(f"K1 core latent heat at the end {latent[1]:.6g} J; region volumes {volumes}")
        assert latent[1] > 0 and volumes[0] != volumes[1]
        assert np.max(np.abs(kind["outward_radiative_heat_rate"])) > 0


# ============================================================================= K2: the zero-dimensional closed form

K2 = dict(ks=1.0, kl=0.5, cs=2.0e6, cl=3.0e6, L=1.0e8, Ts=300.0, T0=290.0, Q=1.0e5, end=1500.0, steps=40,
          side=0.01)


def k2_data(width, times=None, size="5 mm"):
    pc = {"solid": {"thermal_conductivity": f"{K2['ks']} W/(m K)", "volumetric_heat_capacity": f"{K2['cs']} J/(m^3 K)"},
          "liquid": {"thermal_conductivity": f"{K2['kl']} W/(m K)", "volumetric_heat_capacity": f"{K2['cl']} J/(m^3 K)"},
          "volumetric_latent_heat": f"{K2['L']} J/m^3"}
    if width == 0:
        pc["melting_temperature"] = f"{K2['Ts']} K"
    else:
        pc["solidus_temperature"], pc["liquidus_temperature"] = f"{K2['Ts']} K", f"{K2['Ts'] + width} K"
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
            "background": {"material": None},
            "features": [{"name": "box", "type": "layers", "z0": 0,
                          "layers": [{"name": "box", "thickness": 10, "material": "pcm"}]}]}
    if times is None:
        times = [K2["end"] * k / K2["steps"] for k in range(K2["steps"] + 1)]
    return {"openphysics": "0.3", "name": f"k2_box_{width}K", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"pcm": {"source": "illustrative values for the test (not a material)", "phase_change": pc}},
            "physics": {"pc": {"type": PHYSICS, "initial_temperature": f"{K2['T0']} K",
                               "heat_source_density": f"{K2['Q']} W/m^3"}},
            "study": _times(times), "mesh": {"element_size": size}}


def k2_result(width):
    return solved(("k2", width), lambda: k2_data(width))


def inverse_graph(H, width):
    """(T, f) of the enthalpy H (J/m^3; 0 at the solidus, solid) of the K2 material: H(T) = c_s (T - T_s) below,
    c_m (T - T_s) + L (T - T_s)/w across the range w (c_m the mean capacity), c_m w + L + c_l (T - T_l) above; an
    isothermal plateau 0 <= H <= L at T_s with f = H / L."""
    cs, cl, L, Ts = K2["cs"], K2["cl"], K2["L"], K2["Ts"]
    if H <= 0:
        return Ts + H / cs, 0.0
    if width == 0:
        if H <= L:
            return Ts, H / L
        return Ts + (H - L) / cl, 1.0
    cm = 0.5 * (cs + cl)
    top = cm * width + L
    if H < top:
        T = Ts + H / (cm + L / width)
        return T, (T - Ts) / width
    return Ts + width + (H - top) / cl, 1.0


def k2_measured(width):
    result = k2_result(width)
    a = result.arrays()
    t = a["time"]
    V = K2["side"] ** 3
    H_mean = K2["cs"] * (K2["T0"] - K2["Ts"]) + K2["Q"] * t
    stored = a["stored_heat"]
    exact = V * K2["Q"] * t[1:]
    start = V * K2["cs"] * (K2["T0"] - K2["Ts"])
    graph = np.array([inverse_graph(h, width) for h in H_mean])
    df = np.abs(a["liquid_fraction"].mean(axis=1) - graph[:, 1])
    assert graph[0, 1] == 0.0 and graph[-1, 1] == 1.0                   # solid through melting to liquid
    assert a["temperature"].shape == (K2["steps"] + 1, result.mesh.num_nodes)
    return {"a": float(np.max(np.abs(stored[1:] - stored[0] - exact) / exact)),
            "b": abs(stored[0] - start) / abs(start),
            "c": float(np.max(np.abs(a["temperature"].mean(axis=1) - graph[:, 0]))),
            "f": float(df.max()), "f_at": float(t[int(np.argmax(df))]),
            "split": _relative(a["latent_heat"].sum(axis=1) + a["sensible_heat"].sum(axis=1), stored)}


@pytest.mark.parametrize("width", [0, 1], ids=["isothermal", "1K-range"])
def test_k2_the_insulated_box_keeps_the_closed_form_heat_and_temperature(width):
    m = k2_measured(width)
    print(f"K2 {width} K: (a) {m['a']:.2e} (1e-11), (b) {m['b']:.2e} (1e-12), (c) |dT| {m['c']:.2e} K (1e-9), "
          f"latent + sensible {m['split']:.2e} (1e-12)")
    assert m["a"] <= 1e-11 and m["b"] <= 1e-12 and m["c"] <= 1e-9 and m["split"] <= 1e-12


@pytest.mark.parametrize("width", [0, 1], ids=["isothermal", "1K-range"])
def test_k2_the_mean_liquid_fraction_follows_the_inverse_graph(width):
    m = k2_measured(width)
    print(f"K2 {width} K: mean liquid fraction |df| {m['f']:.3e} (1e-9), worst at {m['f_at']:g} s")
    assert m["f"] <= 1e-9


# ============================================================================= K3: the two-phase Neumann problem

NEUMANN = dict(ks=0.1, kl=1.0, cs=1.0e6, cl=1.0e6, L=1.0e7, Tm=273.15, Ti=263.15, Tw=283.15, length=0.1, side=0.005)
K3_TIMES = [1100.0 * (k / 150) ** 2 for k in range(151)]
K3_JUDGED = (75, 100, 125, 150)


def _alpha():
    return NEUMANN["ks"] / NEUMANN["cs"], NEUMANN["kl"] / NEUMANN["cl"]


def neumann_lambda():
    """The root of the two-phase flux balance at the front, by brentq."""
    a_s, a_l = _alpha()
    nu = math.sqrt(a_l / a_s)
    ks, kl, L, Tm, Ti, Tw = (NEUMANN[k] for k in ("ks", "kl", "L", "Tm", "Ti", "Tw"))

    def balance(lam):
        return (kl * (Tw - Tm) * math.exp(-lam ** 2) / (math.erf(lam) * math.sqrt(math.pi * a_l))
                - ks * (Tm - Ti) * math.exp(-(lam * nu) ** 2) / (math.erfc(lam * nu) * math.sqrt(math.pi * a_s))
                - L * lam * math.sqrt(a_l))
    return brentq(balance, 1e-6, 5.0, xtol=1e-15, rtol=1e-15)


def neumann_front(t):
    return 2.0 * neumann_lambda() * np.sqrt(_alpha()[1] * np.asarray(t, dtype=float))


def neumann_temperature(x, t):
    a_s, a_l = _alpha()
    lam = neumann_lambda()
    nu = math.sqrt(a_l / a_s)
    Tm, Ti, Tw = NEUMANN["Tm"], NEUMANN["Ti"], NEUMANN["Tw"]
    x = np.asarray(x, dtype=float)
    liquid = Tw - (Tw - Tm) * erf(x / (2 * math.sqrt(a_l * t))) / math.erf(lam)
    solid = Ti + (Tm - Ti) * erfc(x / (2 * math.sqrt(a_s * t))) / math.erfc(lam * nu)
    return np.where(x < neumann_front(t), liquid, solid)


def k3_data(n, route="extrude"):
    if route == "extrude":
        features = [{"name": "bar", "type": "layers", "z0": 0,
                     "layers": [{"name": "bar", "thickness": NEUMANN["length"], "material": "pcm"}]}]
    else:
        features = [{"name": "bar", "type": "box", "xmin": 0, "xmax": NEUMANN["side"], "ymin": 0,
                     "ymax": NEUMANN["side"], "zmin": 0, "zmax": NEUMANN["length"], "material": "pcm"}]
    comp = {"dimension": "3d", "length_unit": "m",
            "domain": {"xmin": 0, "xmax": NEUMANN["side"], "ymin": 0, "ymax": NEUMANN["side"], "zmin": 0,
                       "zmax": NEUMANN["length"]},
            "background": {"material": None}, "features": features}
    pc = {"solid": {"thermal_conductivity": "0.1 W/(m K)", "volumetric_heat_capacity": "1e6 J/(m^3 K)"},
          "liquid": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "1e6 J/(m^3 K)"},
          "volumetric_latent_heat": "1e7 J/m^3", "melting_temperature": "273.15 K"}
    wall = [NEUMANN["Ti"]] + [NEUMANN["Tw"]] * (len(K3_TIMES) - 1)
    return {"openphysics": "0.3", "name": f"k3_neumann_bar_{n}", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"pcm": {"source": "the two-phase Neumann problem, St = 1 on each side (not a material)",
                                  "phase_change": pc}},
            "physics": {"pc": {"type": PHYSICS, "initial_temperature": f"{NEUMANN['Ti']} K",
                               "prescribed_temperature": {"z0": {"unit": "K", "values": wall}}}},
            "study": _times(K3_TIMES), "mesh": {"element_size": f"{NEUMANN['length'] / n} m"}}


def k3_result(n, route="extrude"):
    return solved(("k3", n, route), lambda: k3_data(n, route))


def front_error(result):
    s = np.asarray(result.arrays()["melted_volume"])[:, 0] / NEUMANN["side"] ** 2
    t = np.array(K3_TIMES)
    exact = neumann_front(t)
    judged = list(K3_JUDGED)
    return float(np.max(np.abs(s[judged] - exact[judged]) / exact[judged])), s[judged], exact[judged]


def temperature_error(result):
    nodes, tets = np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets)
    pts = nodes[tets]
    vol = np.abs(np.einsum("ti,ti->t", pts[:, 1] - pts[:, 0], np.cross(pts[:, 2] - pts[:, 0], pts[:, 3] - pts[:, 0]))) / 6
    w = np.bincount(tets.ravel(), weights=np.repeat(vol / 4, 4), minlength=len(nodes))
    T = result.arrays()["temperature"][-1]
    exact = neumann_temperature(nodes[:, 2], K3_TIMES[-1])
    return float(np.sqrt(np.sum(w * (T - exact) ** 2) / w.sum()) / (NEUMANN["Tw"] - NEUMANN["Tm"]))


def semi_infinite_share():
    """(T_ex(L, t) - T_i) / (T_m - T_i) at x = L at each judging time: the bar is long enough for the closed form."""
    out = [(float(neumann_temperature(NEUMANN["length"], K3_TIMES[k])) - NEUMANN["Ti"]) / (NEUMANN["Tm"] - NEUMANN["Ti"])
           for k in K3_JUDGED]
    return max(out)


def test_k3_a_neumann_front_at_n64():
    result = k3_result(64)
    e_s, s, exact = front_error(result)
    print(f"K3 (a) n = 64: lambda {neumann_lambda():.6g}; nodes {result.mesh.num_nodes}, tetrahedra "
          f"{result.mesh.num_tets}; front {np.round(s * 1e3, 3)} mm against {np.round(exact * 1e3, 3)} mm; "
          f"e_s {e_s:.3e} (3e-2); semi-infinite {semi_infinite_share():.2e} (1e-6)")
    assert abs(neumann_lambda() - 0.44697) < 5e-6
    assert (result.mesh.num_nodes, result.mesh.num_tets) == (1625, 6144)
    assert semi_infinite_share() <= 1e-6
    assert e_s <= 3e-2


#: K3 (b), (c) and (e) are registered, not met: the n = 128 bar is over the kind's own value limit, so they cannot
#: run. The registered thresholds are kept here and in the docs' register; the test records that the case is refused,
#: and is not an assertion of the thresholds (recorded, not asserted).
K3_N128_NOT_MET = {"K3 (b) e_s": 1.5e-2, "K3 (c) e_T": 1e-2, "K3 (e)": "e_s(128) < e_s(64)"}
K3_N128_VALUES = 151 * (10_449 + 3 * 49_152)


@pytest.mark.slow
def test_k3_b_c_e_the_n128_bar_is_refused_by_the_value_limit(record_property):
    """Registered, not met (K3 (b), (c), (e)): the n = 128 bar is refused before the solve by the value limit;
    the thresholds in K3_N128_NOT_MET are recorded, not asserted."""
    with pytest.raises(DocumentError) as caught:
        k3_result(128)
    record_property("registered_not_met", "K3 (b), (c), (e): refused by the value limit")
    record_property("values", K3_N128_VALUES)
    record_property("thresholds", repr(K3_N128_NOT_MET))
    print(f"K3 (b), (c), (e): refused, {K3_N128_VALUES:,} values over {MAXIMUM_VALUES:,}; registered thresholds "
          f"{K3_N128_NOT_MET} (registered, not met: not runnable)")
    assert caught.value.code == "E-CONTRACT" and caught.value.path == "study.time"
    assert f"{K3_N128_VALUES:,}" in str(caught.value) and K3_N128_VALUES > MAXIMUM_VALUES


@pytest.mark.slow
def test_k3_f_neumann_front_on_the_build_mesh3d_route():
    result = k3_result(64, "builder")
    e_s, s, exact = front_error(result)
    print(f"K3 (f) build_mesh3d route, h = 1.5625 mm: {result.mesh.num_nodes} nodes, {result.mesh.num_tets} "
          f"tetrahedra; route {result.route}; e_s {e_s:.3e} (3e-2)")
    assert result.route != "extrude"
    assert e_s <= 3e-2


# ============================================================================= K4: the heat balance from the arrays

K4_CASES = {"K1": lambda: k1_result(), "K2-isothermal": lambda: k2_result(0), "K2-1K": lambda: k2_result(1),
            "K3a": lambda: k3_result(64)}


@pytest.mark.parametrize("case", list(K4_CASES))
def test_k4_the_heat_balance_from_the_saved_rates(case):
    a = K4_CASES[case]().arrays()
    s = lambda k: a[k].sum(axis=1)                                           # noqa: E731
    net = s("generated_heat_rate") + s("reaction_heat_rate") - s("outward_prescribed_heat_rate") \
        - s("outward_convective_heat_rate") - s("outward_radiative_heat_rate")
    recomputed = s("heat_storage_rate") - net
    magnitude = a["heat_rate_magnitude"]
    e_i = float(np.max(np.abs(recomputed - a["heat_rate_imbalance"]) / magnitude))
    e_ii = float(np.max(np.abs(a["heat_rate_imbalance"]) / magnitude))
    dt = np.diff(a["time"])
    gained = a["stored_heat"][1:] - a["stored_heat"][0]
    e_cum = float(np.max(np.abs(gained - np.cumsum(dt * net)) / np.cumsum(dt * magnitude)))
    print(f"K4 {case}: (i) {e_i:.2e} (1e-12), (ii) {e_ii:.2e} (1e-10), cumulative {e_cum:.2e} (1e-10)")
    assert e_i <= 1e-12 and e_ii <= 1e-10 and e_cum <= 1e-10


# ============================================================================= K5: regions

def test_k5_regions_of_k1():
    result = k1_result()
    a = result.arrays()
    names = list(result.mesh.region_names)
    inert, core = names.index("background"), names.index("core")
    tets, reg = np.asarray(result.mesh.tets), np.asarray(result.mesh.regions)
    only_inert = np.ones(result.mesh.num_nodes, dtype=bool)
    only_inert[np.unique(tets[reg == core])] = False
    pts = np.asarray(result.mesh.nodes)[tets]
    vol = np.abs(np.einsum("ti,ti->t", pts[:, 1] - pts[:, 0], np.cross(pts[:, 2] - pts[:, 0], pts[:, 3] - pts[:, 0]))) / 6
    summary = result.summary()
    volumes = np.array([summary["regions"][r]["volume"]["value"] for r in names])
    by_tets = np.array([vol[reg == i].sum() for i in range(len(names))])
    e_split = _relative(a["latent_heat"].sum(axis=1) + a["sensible_heat"].sum(axis=1), a["stored_heat"])
    e_vol = _relative(volumes, by_tets)
    print(f"K5: inert latent max {np.max(np.abs(a['latent_heat'][:, inert])):.3g}, melted "
          f"{np.max(np.abs(a['melted_volume'][:, inert])):.3g}, f at inert-only nodes "
          f"{np.max(a['liquid_fraction'][:, only_inert]):.3g}; core latent {a['latent_heat'][-1, core]:.6g} J; "
          f"split {e_split:.2e} (1e-12); volumes {volumes} against {by_tets}: {e_vol:.2e} (1e-12)")
    assert summary["mesh"]["regions"] == names and [summary["regions"][r]["kind"] for r in names] == ["inert",
                                                                                                    "phase_change"]
    assert np.max(np.abs(a["latent_heat"][:, inert])) == 0.0 and np.max(np.abs(a["melted_volume"][:, inert])) == 0.0
    assert np.max(np.abs(a["liquid_fraction"][:, only_inert])) == 0.0 and only_inert.any()
    assert a["latent_heat"][-1, core] > 0 and volumes[0] != volumes[1]
    assert e_split <= 1e-12 and e_vol <= 1e-12


# ============================================================================= K6: units and saved files

def test_k6_the_cli_run_writes_the_four_files_and_fields_npz_equals_the_result(tmp_path):
    from physmat import units
    from simcase.phase_change3d import FIELDS
    model = tmp_path / "k1.json"
    model.write_text(json.dumps(k1_data()), encoding="utf-8")
    out = tmp_path / "out"
    # the child imports the packages this process imports (a worktree's, or the installed ones)
    import importlib
    roots = [str(Path(importlib.import_module(m).__file__).resolve().parents[1])
             for m in ("simcase", "galerkin", "physmat", "meshine", "meshloom")]
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([*roots, os.environ.get("PYTHONPATH", "")]))
    done = subprocess.run([sys.executable, "-m", "simcase", "run", str(model), "-o", str(out), "-q"],
                          capture_output=True, text=True, env=env, timeout=600)
    assert done.returncode == 0, done.stderr
    files = sorted(p.name for p in out.iterdir())
    result = k1_result()
    arrays = result.arrays()
    with np.load(out / "fields.npz", allow_pickle=False) as saved:
        names = [k for k in saved.files if k not in ("result_format", "field_layout", "metadata_json")]
        unequal = [k for k in names if not (saved[k].dtype == arrays[k].dtype and np.array_equal(saved[k], arrays[k]))]
        layout = (str(saved["result_format"]), str(saved["field_layout"]))
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    nt = len(arrays["time"])
    axes = {"time": nt, "time[1:]": nt - 1}
    wrong_axis = [k for k, (q, loc, axis, comp) in FIELDS.items() if axis in axes and arrays[k].shape[0] != axes[axis]]
    units_wrong = [k for k, (q, *_r) in FIELDS.items()
                   if (q is None and k not in ("tetrahedra", "tetrahedron_regions"))
                   or (q is not None and summary["field_units"].get(k) != units.quantity(q).unit)]
    print(f"K6: files {files}; arrays {len(names)}; unequal {unequal}; layout {layout}; wrong time axis {wrong_axis}; "
          f"units wrong {units_wrong}")
    assert files == ["fields.npz", "log.txt", "model.json", "summary.json"]
    assert sorted(names) == sorted(arrays) == sorted(FIELDS) and unequal == []
    assert layout == ("thermal.phase_change3d-result-v1", "thermal-phase-change3d-p1-node-tet-regions-v1")
    assert wrong_axis == [] and units_wrong == []


# ============================================================================= K7: refusals

def _k1(f):
    data = k1_data()
    f(data)
    return data


def _p(data):
    return data["physics"]["pc"]


def _pcm(data):
    return data["materials"]["pcm"]["phase_change"]


def _void_bottom(group):
    """A void bottom layer on the extrude route: z0 holds no face, and a condition on z0 passes the reader."""
    data = k3_data(16)
    data["study"] = _times([0, 1, 2])
    data["geometry"]["components"]["c"]["features"][0]["layers"] = [
        {"name": "gap", "thickness": 0.02, "material": None}, {"name": "bar", "thickness": 0.08, "material": "pcm"}]
    p = _p(data)
    p.pop("prescribed_temperature")
    if group == "prescribed_temperature":
        p["prescribed_temperature"] = {"z0": "263.15 K"}
    else:
        p["convection"] = {"z0": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}
    return data


def _swap(pc):
    pc.pop("melting_temperature")
    pc.update(solidus_temperature="311 K", liquidus_temperature="311 K")


REFUSED = {
    # by name, before the slots
    "heat_source_window": (lambda d: _p(d).update(heat_source_window=["0 s", "20 s"]),
                           "E-CONTRACT", "physics.pc.heat_source_window", "heat_source_window"),
    "natural_convection": (lambda d: _p(d).update(natural_convection={}),
                           "E-CONTRACT", "physics.pc.natural_convection", "natural_convection"),
    "enclosure_radiation": (lambda d: _p(d).update(enclosure_radiation={}),
                            "E-CONTRACT", "physics.pc.enclosure_radiation", "enclosure_radiation"),
    "initial_temperature with a type": (
        lambda d: _p(d).update(initial_temperature={"type": "affine", "reference_temperature": "300 K",
                                                    "temperature_gradient": {"unit": "K/m", "values": [0, 0, 0]}}),
        "E-CONTRACT", "physics.pc.initial_temperature", "initial_temperature"),
    "2d component": (lambda d: d["geometry"]["components"]["c"].update(dimension="2d"),
                     "E-CONTRACT", "geometry.components.c.dimension", "three-dimensional: give one 3d component"),
    "axisymmetric component": (lambda d: d["geometry"]["components"]["c"].update(dimension="axisymmetric"),
                               "E-CONTRACT", "geometry.components.c.dimension",
                               "three-dimensional: give one 3d component"),
    "thermal_conductivity on the entry": (lambda d: _p(d).update(thermal_conductivity="1 W/(m K)"),
                                          "E-CONTRACT", "physics.pc.thermal_conductivity", "thermal_conductivity"),
    "volumetric_heat_capacity on the entry": (lambda d: _p(d).update(volumetric_heat_capacity="1e6 J/(m^3 K)"),
                                              "E-CONTRACT", "physics.pc.volumetric_heat_capacity",
                                              "volumetric_heat_capacity"),
    "heat_source_density per region": (lambda d: _p(d).update(heat_source_density={"core": "1 W/m^3"}),
                                       "E-CONTRACT", "physics.pc.heat_source_density", "one constant"),
    "results.plots": (lambda d: d.update(results={"plots": True}), "E-CONTRACT", "results.plots", "plots"),
    "format 0.2": (lambda d: d.update(openphysics="0.2"), "E-FORMAT", "openphysics", "0.3"),
    # by value, before meshing
    "neither melting form": (lambda d: _pcm(d).pop("melting_temperature"),
                             "E-CONTRACT", "materials.pcm.phase_change", "melting_temperature"),
    "both melting forms": (lambda d: _pcm(d).update(solidus_temperature="300 K", liquidus_temperature="301 K"),
                           "E-CONTRACT", "materials.pcm.phase_change.melting_temperature", "melting_temperature"),
    "solidus >= liquidus": (lambda d: _swap(_pcm(d)), "E-CONTRACT", "materials.pcm.phase_change.liquidus_temperature",
                            "liquidus_temperature"),
    "negative latent heat": (lambda d: _pcm(d).update(volumetric_latent_heat="-1 J/m^3"),
                             "E-DOMAIN", "materials.pcm.phase_change.volumetric_latent_heat", "volumetric_latent_heat"),
    "material of neither form": (lambda d: d["materials"].update(block={"electrical_conductivity": "1 S/m"}),
                                 "E-CONTRACT", "materials.block.thermal_conductivity", "thermal_conductivity"),
    "inert property missing": (lambda d: d["materials"]["block"].pop("volumetric_heat_capacity"),
                               "E-CONTRACT", "materials.block.volumetric_heat_capacity", "volumetric_heat_capacity"),
    "consistent mass with latent heat": (lambda d: _p(d).update(mass="consistent"),
                                         "E-CONTRACT", "physics.pc.mass", "mass"),
    "emissivity above 1": (lambda d: _p(d)["radiation"]["z1"].update(emissivity=1.5),
                           "E-DOMAIN", "physics.pc.radiation.z1.emissivity", "emissivity"),
    "radiation ambient at 0 K": (lambda d: _p(d)["radiation"]["z1"].update(ambient_temperature="0 K"),
                                 "E-DOMAIN", "physics.pc.radiation.z1.ambient_temperature", "ambient_temperature"),
    "initial_temperature of an unknown region": (
        lambda d: _p(d).update(initial_temperature={"background": "305 K", "core": "300 K", "lid": "300 K"}),
        "E-CONTRACT", "physics.pc.initial_temperature.lid", "lid"),
    "initial_temperature missing a region": (lambda d: _p(d).update(initial_temperature={"background": "305 K"}),
                                             "E-CONTRACT", "physics.pc.initial_temperature", "core"),
    "201 study times": (lambda d: d.update(study=_times(range(201))), "E-CONTRACT", "study.time", "200"),
    "element_order 2": (lambda d: d["mesh"].update(element_order=2), "E-CONTRACT", "mesh.element_order",
                        "element_order"),
}


@pytest.mark.parametrize("case", list(REFUSED))
def test_k7_each_refusal_gives_its_path_and_code_and_names_the_key(case):
    change, code, path, key = REFUSED[case]
    got = _refusal(_k1(change))
    print(f"K7 {case}: {got[0]} at {got[1]}: {got[2][:160]}")
    assert got[:2] == (code, path) and key in got[2]


@pytest.mark.parametrize("group", ["prescribed_temperature", "convection"])
def test_k7_a_boundary_name_that_selects_no_face_is_refused_after_meshing(group):
    code, path, words = _refusal(_void_bottom(group), at_run=True)
    print(f"K7 no face ({group}): {code} at {path}: {words}")
    assert (code, path) == ("E-CONTRACT", f"physics.pc.{group}.z0") and "z0" in words and "selects no mesh" in words


def test_k7_the_value_and_time_limits_at_the_check_functions():
    from simcase import phase_change3d as pc3
    assert (pc3.MAXIMUM_TIMES, pc3.MAXIMUM_VALUES) == (200, 20_000_000)
    pc3.check_times(200)
    with pytest.raises(DocumentError) as err:
        pc3.check_times(201)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "study.time")
    # exactly the limit: 200 x (25,000 + 3 x 25,000) = 20,000,000
    assert pc3.check_values(200, 25_000, 25_000) == 20_000_000
    with pytest.raises(DocumentError) as err:
        pc3.check_values(200, 25_001, 25_000)           # one over: 20,000,200
    print(f"K7 limits: {err.value.code} at {err.value.path}: {err.value}")
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "study.time") and "20,000,000" in str(err.value)
    with pytest.raises(DocumentError):
        pc3.check_values(1, 0, 6_666_667)               # the heat flux alone, 3 x 6,666,667 > 20,000,000


def test_k7_a_radiating_node_at_or_below_0_k_is_refused_before_the_solve(monkeypatch):
    from simcase import phase_change3d as pc3
    original = pc3.initial_argument

    def cold(p, mesh):
        out = original(p, mesh)
        out["background"] = -1.0                       # the reader refuses 0 K: given here past it
        return out
    monkeypatch.setattr(pc3, "initial_argument", cold)
    code, path, words = _refusal(k1_data(), at_run=True)
    print(f"K7 radiating node: {code} at {path}: {words}")
    assert (code, path) == ("E-CONTRACT", "physics.pc.initial_temperature.background") and "radiat" in words


def test_k7_an_interior_prescribed_node_is_the_engines_refusal_at_the_entry(monkeypatch):
    from simcase import phase_change3d as pc3
    original = pc3.thermal3d.prescribed_nodes

    def with_interior(doc, mesh, built):
        fixed, by_key = original(doc, mesh, built)
        inside = int(np.argmin(np.linalg.norm(np.asarray(mesh.nodes) - 0.005, axis=1)))
        fixed[inside] = next(iter(fixed.values()))
        return dict(sorted(fixed.items())), by_key
    monkeypatch.setattr(pc3.thermal3d, "prescribed_nodes", with_interior)
    code, path, words = _refusal(k1_data(), at_run=True)
    print(f"K7 interior node: {code} at {path}: {words}")
    assert (code, path) == ("E-CONTRACT", "physics.pc") and "not on the exterior boundary" in words


def test_k7_a_conductivity_table_left_by_the_start_is_the_engines_refusal_at_the_entry():
    data = k1_data()
    data["materials"]["block"]["thermal_conductivity"] = {
        "model": "temperature_table", "temperature": {"unit": "K", "values": [200, 250, 300]},
        "values": {"unit": "W/(m K)", "values": [20, 21, 22]}}
    code, path, words = _refusal(data, at_run=True)
    print(f"K7 table range: {code} at {path}: {words}")
    assert (code, path) == ("E-CONTRACT", "physics.pc") and "table" in words


def test_k7_a_step_that_does_not_converge_is_e_solve_with_its_time_index(monkeypatch):
    import galerkin.phase_change3d as engine
    monkeypatch.setattr(engine, "MAX_ITERATIONS", 2)
    monkeypatch.setattr(engine, "ITERATIONS_PER_NODE", 0)
    code, path, words = _refusal(k1_data(), at_run=True)
    print(f"K7 non-convergence: {code} at {path}: {words}")
    assert (code, path) == ("E-SOLVE", "study.time") and "time index 1" in words and "(20 s)" in words


# ============================================================================= K8: warnings

def test_k8_w_phase_inexact_appears_only_when_the_test_forces_inexact_directions(monkeypatch):
    import galerkin._spd_solve as spd
    import galerkin.phase_change3d as engine
    data = k2_data(1, times=[0, 10, 20, 30], size="2.5 mm")
    monkeypatch.setattr(spd, "ITERATIVE_ABOVE", 10)
    monkeypatch.setattr(engine, "DIRECT_FALLBACK_NODES", 10)
    monkeypatch.setattr(engine, "CORRECTION_LIMIT", 0.0)
    forced = run(Document.from_dict(data), verbose=False)
    monkeypatch.undo()
    warned = [d for d in forced.doc.diagnostics if d.code == "W-PHASE-INEXACT"]
    others = {name: [d.code for d in r.doc.diagnostics]
              for name, r in (("K1", k1_result()), ("K1 consistent", k1_result(True)), ("K2", k2_result(0)),
                              ("K2 range", k2_result(1)), ("K3a", k3_result(64)))}
    print(f"K8 W-PHASE-INEXACT: inexact directions {forced.solved.inexact_directions}, free nodes "
          f"{forced.mesh.num_nodes}; {[d.message for d in warned]}")
    assert forced.mesh.num_nodes > 10 and int(np.sum(forced.solved.inexact_directions)) > 0
    assert len(warned) == 1 and warned[0].path == "study.time"
    assert not [n for n, codes in others.items() if "W-PHASE-INEXACT" in codes]


def test_k8_i_default_boundary_lists_the_insulated_boundaries():
    result = k1_result()
    notes = sorted(d.path for d in result.doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY")
    print(f"K8 I-DEFAULT-BOUNDARY: {notes}; summary insulated {result.summary()['insulated']}")
    assert notes == ["physics.pc.prescribed_temperature.y1", "physics.pc.prescribed_temperature.z0"]
    assert result.summary()["insulated"] == ["y1", "z0"]


# ============================================================================= K9: the slot table

def test_k9_the_frozen_slot_table_holds_the_kinds_slots_and_no_key_is_unread():
    from importlib import resources
    from simcase import slots
    from simcase.phase_change3d import KIND_NAME, _slots
    assert slots._main(["--check"]) == 0
    table = json.loads(resources.files("simcase").joinpath(slots.TABLE_FILE).read_text(encoding="utf-8"))
    patterns = {e["pattern"] for e in table["slots"] if e.get("physics_kind") == KIND_NAME}
    missing = [e["pattern"] for e in _slots() if e["pattern"].startswith("physics.") and e["pattern"] not in patterns]
    doc = Document.from_dict(k1_data())
    doc.validate()
    unread = [d for d in doc.diagnostics if d.code == "E-UNREAD"]
    print(f"K9: {len(patterns)} slots of {KIND_NAME} in the table; missing {missing}; unread {unread}")
    assert table["kinds"][KIND_NAME] == [PHYSICS] and missing == [] and unread == []
    assert simcase.result_types(k1_data())[0].__name__ == "PhaseChange3DRunResult"


# ============================================================================= K10: the engine's bound warning

REASON = "the strong convection is the point of this case"


def k10_data():
    """The engine's bound-warning case W6 as a document: an 8 x 8 x 40 mm bar on the extrude route, 2 mm elements, one
    inert material (k 0.55 W/(m K), c 4e6 J/(m^3 K)), from 293.15 K, z0 held at 293.15 K, convection h = 5000 W/(m^2 K)
    to 393.15 K on the bar's y = ymax side (the engine's y1; ``top`` on the extrude route), times 0, 1, ..., 10 s."""
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 8, "ymin": 0, "ymax": 8, "zmin": 0, "zmax": 40},
            "background": {"material": None},
            "features": [{"name": "bar", "type": "layers", "z0": 0,
                          "layers": [{"name": "bar", "thickness": 40, "material": "inert"}]}]}
    return {"openphysics": "0.3", "name": "k10_strong_convection", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"inert": {"thermal_conductivity": "0.55 W/(m K)",
                                    "volumetric_heat_capacity": "4e6 J/(m^3 K)"}},
            "physics": {"pc": {"type": PHYSICS, "initial_temperature": "293.15 K",
                               "prescribed_temperature": {"z0": "293.15 K"},
                               "convection": {"top": {"heat_transfer_coefficient": "5000 W/(m^2 K)",
                                                      "ambient_temperature": "393.15 K"}}}},
            "study": _times(range(11)), "mesh": {"element_size": "2 mm"}}


def k10_result():
    return solved(("k10",), k10_data)


def engine_warnings(result):
    """The PhaseChange3DBoundWarning texts of the engine called directly on the run's mesh with the run's inputs."""
    import warnings
    from galerkin.phase_change3d import PhaseChange3DBoundWarning, solve_phase_change_heat_3d
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        direct = solve_phase_change_heat_3d(result.mesh, **result.inputs)
    return [str(w.message) for w in seen if issubclass(w.category, PhaseChange3DBoundWarning)], direct


def bound_diagnostics(result):
    return [d for d in result.doc.diagnostics if d.code == "W-PHASE-BOUNDS"]


def test_k10_a_the_bound_warning_and_the_summarys_temperature_bounds():
    result = k10_result()
    texts, direct = engine_warnings(result)
    found = bound_diagnostics(result)
    engine = direct.temperature_bounds
    summary = result.summary()["temperature_bounds"]
    times = np.asarray(direct.time)
    floats = [k for k in ("lower", "upper", "minimum", "maximum") if
              np.asarray(summary[k], dtype=float).tobytes() != np.asarray(engine[k], dtype=float).tobytes()]
    at = {k: (summary[k]["node"], summary[k]["time_index"]) == tuple(int(v) for v in engine[k])
          and summary[k]["time"] == float(times[engine[k][1]]) for k in ("minimum_at", "maximum_at")}
    print(f"K10 (a): {len(found)} W-PHASE-BOUNDS at {[d.path for d in found]}; engine {len(texts)}; causes "
          f"{summary['causes']}; maximum {summary['maximum'] - summary['upper']:.4g} K above, minimum "
          f"{summary['minimum'] - summary['lower']:.4g} K; floats unequal {floats}; at {at}")
    assert [d.message for d in found] == texts and {d.path for d in found} == {"physics.pc"}
    assert floats == [] and all(at.values())
    assert {k: summary[k] for k in ("lower_checked", "upper_checked")} == \
        {k: engine[k] for k in ("lower_checked", "upper_checked")} and summary["causes"] == list(engine["causes"])
    assert all(d.code == "W-PHASE-BOUNDS" for d in found)
    assert "convection" in summary["causes"] and summary["maximum"] > summary["upper"] == 393.15   # the upper side


@pytest.mark.slow
def test_k10_a_count_of_bound_warnings_on_the_extrude_mesh(record_property):
    """Registered, not met (K10 (a)'s count): the registered count is exactly one W-PHASE-BOUNDS on the upper side;
    on the extrude mesh the engine warns on both sides, and the kind passes on both. The count is recorded, not
    asserted against the registered one; what is asserted is that the kind passes on exactly what the engine says."""
    result = k10_result()
    found = bound_diagnostics(result)
    texts, _direct = engine_warnings(result)
    bounds = result.summary()["temperature_bounds"]
    sides = [side for side, past in (("lower", bounds["minimum"] < bounds["lower"]),
                                     ("upper", bounds["maximum"] > bounds["upper"])) if past]
    record_property("registered_not_met", "K10 (a) count: registered 1")
    record_property("count", len(found))
    print(f"K10 (a) count: {len(found)} (registered 1, registered, not met); sides past their bound {sides}; "
          f"causes {bounds['causes']}")
    assert [d.message for d in found] == texts                  # the kind passes on what the engine says, verbatim
    assert "upper" in sides and "convection" in bounds["causes"]
    assert any(d.message.startswith("temperature outside the given bounds: upper side") for d in found)


K10_B = {"K1": lambda: k1_result(), "K1 consistent": lambda: k1_result(True), "K2-isothermal": lambda: k2_result(0),
         "K2-1K": lambda: k2_result(1), "K3a": lambda: k3_result(64)}


@pytest.mark.parametrize("case", list(K10_B))
def test_k10_b_the_kind_reports_as_many_bound_warnings_as_the_engine(case):
    result = K10_B[case]()
    texts, _direct = engine_warnings(result)
    found = bound_diagnostics(result)
    print(f"K10 (b) {case}: kind {len(found)}, engine {len(texts)} (expected 0)")
    assert len(found) == len(texts) == 0


def test_k10_c_no_bound_warning_escapes_and_a_foreign_one_does(monkeypatch):
    import warnings
    import galerkin.phase_change3d as engine
    with warnings.catch_warnings(record=True) as plain:
        warnings.simplefilter("always")
        run(Document.from_dict(k10_data()), verbose=False)
    original = engine.solve_phase_change_heat_3d

    def foreign(*args, **kwargs):
        warnings.warn("a foreign warning from inside the solve", UserWarning, stacklevel=1)
        return original(*args, **kwargs)
    monkeypatch.setattr(engine, "solve_phase_change_heat_3d", foreign)
    with warnings.catch_warnings(record=True) as patched:
        warnings.simplefilter("always")
        result = run(Document.from_dict(k10_data()), verbose=False)
    escaped = [w for w in plain + patched if issubclass(w.category, engine.PhaseChange3DBoundWarning)]
    mine = [w for w in patched if str(w.message) == "a foreign warning from inside the solve"]
    print(f"K10 (c): bound warnings escaped {len(escaped)}; foreign {[(w.category.__name__, w.filename) for w in mine]}; "
          f"W-PHASE-BOUNDS {len(bound_diagnostics(result))}")
    assert escaped == [] and len(bound_diagnostics(result)) >= 1
    assert mine and all(w.category is UserWarning and w.filename == __file__ for w in mine)


def _strict(tree, folder):
    from simcase.cli import main
    folder.mkdir()
    (folder / "model.json").write_text(json.dumps(tree), encoding="utf-8")
    code = main(["run", "--strict", "-q", str(folder / "model.json"), "-o", str(folder / "out")])
    return code, json.loads((folder / "out" / "summary.json").read_text(encoding="utf-8"))


def test_k10_d_strict_exits_3_on_the_bound_warning_and_0_with_accept(tmp_path):
    tree = k10_data()
    tree["geometry"]["components"]["c"]["accept"] = {"W-TOP-IS-A-SIDE": "the bar is heated on its y = ymax side"}
    plain, summary = _strict(tree, tmp_path / "plain")
    tree["physics"]["pc"]["accept"] = {"W-PHASE-BOUNDS": REASON}
    accepted, summary_accepted = _strict(tree, tmp_path / "accepted")
    open_codes = sorted({d["code"] for d in summary["diagnostics"] if d["severity"] == "warning"
                         and d["acknowledged"] is None})
    acks = [d["acknowledged"] for d in summary_accepted["diagnostics"] if d["code"] == "W-PHASE-BOUNDS"]
    print(f"K10 (d): --strict {plain} with open {open_codes}; with accept {accepted}, acknowledged {acks}")
    assert plain == 3 and "W-PHASE-BOUNDS" in open_codes
    assert accepted == 0 and acks and all(a == REASON for a in acks)


def test_k6_the_k10a_summary_json_parses_and_holds_temperature_bounds(tmp_path):
    folder = k10_result().save(tmp_path / "out")
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    print(f"K6 (K10 a): temperature_bounds {summary.get('temperature_bounds')}")
    assert "temperature_bounds" in summary and summary["result_format"] == "thermal.phase_change3d-result-v1"


# ============================================================================= the user-pass documents

DOCUMENTS = Path(__file__).resolve().parent / "phase_change3d_documents"


def document(name):
    return json.loads((DOCUMENTS / f"{name}.json").read_text(encoding="utf-8"))


def cube_result():
    """The wax cube heated on its x0 face (343 K from the first step), 2.5 mm, 120 steps of 90 s: about a minute."""
    return solved(("cube",), lambda: document("wall_heated_cube"))


# ============================================================================= K7 after meshing, and on the command line

def test_k7_the_value_limit_after_meshing_is_coded():
    code, path, words = _refusal(k3_data(128), at_run=True)
    print(f"K7 value limit: {code} at {path}: {words[:120]}")
    assert (code, path) == ("E-CONTRACT", "study.time") and "20,000,000" in words


def test_k7_the_tetrahedron_limit_reached_while_meshing_is_coded():
    data = k1_data()
    data["mesh"]["element_count_limit"] = 1000         # above the estimate (792), below the mesh (1,260)
    code, path, words = _refusal(data, at_run=True)
    print(f"K7 tetrahedron limit: {code} at {path}: {words[:160]}")
    assert code and path == "geometry.components.c"


def test_k7_a_constant_wall_unlike_the_start_is_refused_by_the_kind_with_the_2d_advice():
    code, path, words = _refusal(document("constant_wall_unlike_the_start"), at_run=True)
    print(f"K7 wall mismatch: {code} at {path}: {words[:240]}")
    assert (code, path) == ("E-CONTRACT", "physics.pc.prescribed_temperature.x0")
    assert "initial t0 mismatch" in words and "one value per study time" in words and '"values": [295' in words


def test_k7_the_command_line_prints_the_code_and_path_of_a_refusal_during_the_run(tmp_path, capsys):
    from simcase.cli import main
    model = tmp_path / "wall.json"
    model.write_text(json.dumps(document("constant_wall_unlike_the_start")), encoding="utf-8")
    code = main(["run", "-q", str(model), "-o", str(tmp_path / "out")])
    err = capsys.readouterr().err
    print(f"K7 CLI: exit {code}; stderr {err[:300]!r}")
    assert code == 1
    assert "error E-CONTRACT at physics.pc.prescribed_temperature.x0" in err and "initial t0 mismatch" in err


def test_k7_an_error_with_a_partial_result_keeps_its_output(tmp_path, capsys, monkeypatch):
    from simcase import cli

    class Partial:
        def save(self, out):
            Path(out).mkdir(parents=True)

        def summary(self):
            return {"complete": False}
    refusal = DocumentError("study.time: a step stopped", path="study.time", code="E-STEP-STOPPED")
    refusal.partial = Partial()
    monkeypatch.setattr(cli, "run", lambda doc, verbose=True: (_ for _ in ()).throw(refusal))
    model = tmp_path / "k1.json"
    model.write_text(json.dumps(k1_data()), encoding="utf-8")
    code = cli.main(["run", "-q", str(model), "-o", str(tmp_path / "out")])
    err = capsys.readouterr().err
    print(f"K7 partial: exit {code}; stderr {err!r}")
    assert code == 2
    assert err.splitlines() == ["error: study.time: a step stopped",
                                f"error: the run is incomplete; the part computed before it stopped is in {tmp_path / 'out'}/"]


def test_k7_a_wall_at_the_wax_melting_point_on_aluminium_alone_is_accepted():
    result = run(Document.from_dict(document("wall_at_the_melting_point_on_aluminium")), verbose=False)
    print(f"K7 wall on aluminium at 327 K: ran, {result.mesh.num_nodes} nodes")
    assert result.solved.time[-1] == 10800.0


def test_k7_the_same_wall_touching_wax_is_refused():
    data = document("wall_at_the_melting_point_on_aluminium")
    p = data["physics"]["pc"]
    p["prescribed_temperature"] = {"x1": p["prescribed_temperature"]["x0"]}       # x = 44 mm: wax beyond the fins
    p["convection"].pop("x1", None)
    code, path, words = _refusal(data, at_run=True)
    print(f"K7 wall touching wax at 327 K: {code} at {path}: {words[:200]}")
    assert (code, path) == ("E-CONTRACT", "physics.pc.prescribed_temperature.x1") and "melting temperature" in words


# ============================================================================= K11: no W-PHASE-STEP in this kind

def test_k11_no_w_phase_step_in_the_fast_runs_and_the_long_store():
    store = solved(("store",), lambda: document("long_store_hour_steps"))
    one_step = run(Document.from_dict(k2_data(0, times=[0.0, K2["end"]])), verbose=False)   # warned before
    runs = {"K1": k1_result(), "K1 consistent": k1_result(True), "K2": k2_result(0), "K2 range": k2_result(1),
            "K3a": k3_result(64), "K10": k10_result(), "one-step melt": one_step, "long store, 1 h steps": store}
    found = {name: [d.code for d in r.doc.diagnostics if d.code == "W-PHASE-STEP"] for name, r in runs.items()}
    print(f"K11: W-PHASE-STEP {found}; the store's melted volume at 1 h {store.solved.melted_volume[1].sum():.4g} m^3")
    assert not any(found.values()) and "phase_step" not in store.summary()


@pytest.mark.slow
@pytest.mark.parametrize("name", ["wall_heated_cube", "tiny_first_step"])
def test_k11_no_w_phase_step_on_the_wall_heated_cube(name):
    result = cube_result() if name == "wall_heated_cube" else run(Document.from_dict(document(name)), verbose=False)
    codes = sorted({d.code for d in result.doc.diagnostics})
    print(f"K11 {name}: {result.mesh.num_nodes} nodes, {len(result.solved.time) - 1} steps; codes {codes}")
    assert "W-PHASE-STEP" not in codes


def test_k11_an_accept_of_w_phase_step_is_unused():
    data = k2_data(0, times=[0.0, K2["end"]])
    data["physics"]["pc"]["accept"] = {"W-PHASE-STEP": "the steps were chosen"}
    result = run(Document.from_dict(data), verbose=False)
    notes = [d for d in result.doc.diagnostics if d.code == "I-ACCEPT-UNUSED"]
    print(f"K11 accept: {[(d.code, d.path, d.message[:80]) for d in notes]}")
    assert notes and "W-PHASE-STEP" in notes[0].message


def test_k11_the_store_table_is_on_the_page_in_both_languages():
    root = Path(__file__).resolve().parents[2] / "docs"
    numbers = ("6.571e-6", "9.684e-6", "1.0404e-5", "8.262e-6", "8.189e-6", "1.0141e-5", "1.0127e-5", "1.0411e-5",
               "6.197e-6", "9.481e-6", "1.0434e-5", "8.095e-6", "8.016e-6", "1.0124e-5", "1.0105e-5", "1.0441e-5",
               "8.080e-6")
    for page in (root / "packages/simcase/thermal_phase_change3d.md",
                 root / "locales/ko/pages/packages/simcase/thermal_phase_change3d.md"):
        text = page.read_text(encoding="utf-8")
        missing = [n for n in numbers if n not in text]
        print(f"K11 page {page.name} ({page.parent.name}): missing {missing}")
        assert missing == []


# ============================================================================= K12: heat gained since the first time

def _heat_gained(result):
    a, summary = result.arrays(), result.summary()
    s = lambda k: a[k].sum(axis=1)                                           # noqa: E731
    net = s("generated_heat_rate") + s("reaction_heat_rate") - s("outward_prescribed_heat_rate") \
        - s("outward_convective_heat_rate") - s("outward_radiative_heat_rate")
    dt = np.diff(a["time"])
    gained = np.array(summary["heat_gained"]["values"])
    e = float(np.max(np.abs(gained[1:] - np.cumsum(dt * net)) / np.cumsum(dt * a["heat_rate_magnitude"])))
    exact = summary["final"]["heat_gained"]["value"] == float(a["stored_heat"][-1] - a["stored_heat"][0])
    return e, exact, summary["final"]["heat_gained"]["value"], summary["final"]["stored_heat"]["value"]


@pytest.mark.parametrize("case", [pytest.param("wall_heated_cube", marks=pytest.mark.slow), "K1"])
def test_k12_heat_gained_is_the_heat_put_in(case):
    result = cube_result() if case == "wall_heated_cube" else k1_result()
    e, exact, gained, stored = _heat_gained(result)
    print(f"K12 {case}: heat gained {gained:.6g} J (stored heat {stored:.6g} J); cumulative {e:.2e} (1e-10); "
          f"= stored[-1] - stored[0] exactly: {exact}")
    assert e <= 1e-10 and exact


# ============================================================================= K13: the melted share

def test_k13_the_melted_share_is_the_melted_volume_over_the_melting_regions():
    result = k1_result()
    summary, a = result.summary(), result.arrays()
    names = list(result.mesh.region_names)
    core = names.index("core")
    volume = summary["regions"]["core"]["volume"]["value"]
    total = np.array(summary["melted_share"]["values"])
    per = np.array(summary["regions"]["core"]["melted_share"]["values"])
    k2 = k2_result(0).summary()["melted_share"]["values"]
    print(f"K13: K1 share {total[[0, -1]]}, core {per[[0, -1]]}; K2 last {k2[-1]}, K2 first {k2[0]}; "
          f"background has a share: {'melted_share' in summary['regions']['background']}")
    assert np.array_equal(total, a["melted_volume"][:, [core]].sum(axis=1) / volume)
    assert np.array_equal(per, a["melted_volume"][:, core] / volume)
    assert "melted_share" not in summary["regions"]["background"]
    assert k2[-1] == 1.0 and k2[0] == 0.0


# ============================================================================= K14: conduction only

def _notes(result):
    return [d for d in result.doc.diagnostics if d.code == "I-PHASE-CONDUCTION-ONLY"]


@pytest.mark.parametrize("case", [pytest.param("wall_heated_cube", marks=pytest.mark.slow), "K3a", "below solidus",
                                  "inert only"])
def test_k14_the_conduction_only_note(case):
    if case == "wall_heated_cube":
        result, expected = cube_result(), 1
    elif case == "K3a":
        result, expected = k3_result(64), 1
    elif case == "below solidus":
        result, expected = run(Document.from_dict(k2_data(0, times=[0.0, 10.0, 20.0])), verbose=False), 0
    else:
        result, expected = k1_result(True), 0
    notes = _notes(result)
    print(f"K14 {case}: {len(notes)} note(s) {[(d.path, d.message[:90]) for d in notes]}")
    assert len(notes) == expected and all(d.path == "physics.pc" for d in notes)
    for d in notes:
        assert "conduction alone" in d.message and "side or from below" in d.message and "above" not in d.message


# ============================================================================= K16: a melting range never reached

def test_k16_a_melting_point_never_reached_is_noted():
    data = k3_data(64)
    data["materials"]["pcm"]["phase_change"]["melting_temperature"] = "600 K"
    hot = run(Document.from_dict(data), verbose=False)
    notes = [d for d in hot.doc.diagnostics if d.code == "I-PHASE-NOT-REACHED"]
    plain = [d for d in k3_result(64).doc.diagnostics if d.code == "I-PHASE-NOT-REACHED"]
    print(f"K16: {[(d.path, d.message) for d in notes]}; in K3 (a): {len(plain)}")
    assert len(notes) == 1 and notes[0].path == "physics.pc" and "600 K" in notes[0].message
    assert "283.15 K" in notes[0].message and plain == []


def test_k16_a_region_that_starts_inside_its_range_and_stays_is_partly_molten():
    """A start inside a 1 K melting range with nothing driving it: every node keeps its liquid fraction, and the note
    says it stays partly molten (not solid, not liquid)."""
    data = k2_data(1.0, times=[0.0, 100.0, 200.0])
    data["physics"]["pc"].pop("heat_source_density")
    data["physics"]["pc"]["initial_temperature"] = f"{K2['Ts'] + 0.5} K"
    still = run(Document.from_dict(data), verbose=False)
    notes = [d for d in still.doc.diagnostics if d.code == "I-PHASE-NOT-REACHED"]
    print(f"K16 (partly molten): {[d.message for d in notes]}")
    assert len(notes) == 1 and "stays partly molten" in notes[0].message
    assert "stays solid" not in notes[0].message and "stays liquid" not in notes[0].message


# ============================================================================= K17: the heat-step share S

def fields_share(folder):
    """S, its step and time from a saved fields.npz: dq_n = sum_i w_i |H_i[n] - H_i[n-1]|, w the lumped nodal volumes
    V/4 (galerkin's tetrahedron volumes of the saved mesh), S = max dq / sum dq."""
    from galerkin.mesh3d import Mesh3D
    with np.load(folder / "fields.npz", allow_pickle=False) as saved:
        nodes, tets = saved["node_coordinates"], saved["tetrahedra"]
        H, t = saved["volumetric_enthalpy"], saved["time"]
    mesh = Mesh3D(nodes, tets, regions=np.zeros(len(tets), dtype=int), region_names=["all"],
                  tagged_faces={"all": exterior_faces(nodes, tets)})
    w = np.bincount(tets.ravel(), weights=np.repeat(mesh.volumes() * 0.25, 4), minlength=len(nodes))
    dq = np.abs(np.diff(H, axis=0)) @ w
    n = int(np.argmax(dq))
    return {"share": float(dq[n] / np.sum(dq)), "step": n + 1, "time": float(t[n + 1])}


def heat_step_notes(result):
    return [d for d in result.doc.diagnostics if d.code == "I-PHASE-HEAT-STEP"]


def aluminium_wax_box(steps):
    """An insulated 20 x 10 x 10 mm box: 10 mm of aluminium at 400 K beside 10 mm of the user pass's wax at 326 K,
    1800 s in ``steps`` uniform steps. The total stored heat stays constant while the wax melts."""
    cube = document("wall_heated_cube")
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
            "background": {"material": "wax"},
            "features": [{"name": "alu", "type": "box", "xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0,
                          "zmax": 10, "material": "alu"}]}
    return {"openphysics": "0.3", "name": f"aluminium_wax_box_{steps}", "geometry": {"version": 1,
                                                                                    "components": {"c": comp}},
            "materials": {"wax": cube["materials"]["wax"],
                          "alu": {"thermal_conductivity": "200 W/(m K)", "volumetric_heat_capacity": "2.4e6 J/(m^3 K)"}},
            "physics": {"pc": {"type": PHYSICS, "initial_temperature": {"background": "326 K", "alu": "400 K"}}},
            "study": _times([1800.0 * k / steps for k in range(steps + 1)]), "mesh": {"element_size": "2.5 mm"}}


@pytest.mark.parametrize("case", ["K1", "K2", "K3a", "box 3 steps"])
def test_k17_s_in_the_summary_is_the_share_from_fields_npz(case, tmp_path):
    result = {"K1": k1_result, "K2": lambda: k2_result(0), "K3a": lambda: k3_result(64),
              "box 3 steps": lambda: solved(("box", 3), lambda: aluminium_wax_box(3))}[case]()
    folder = result.save(tmp_path / "out")
    mine = json.loads((folder / "summary.json").read_text(encoding="utf-8"))["heat_step_share"]
    theirs = fields_share(folder)
    notes = heat_step_notes(result)
    print(f"K17 {case}: S {mine}; from fields.npz {theirs}; notes {len(notes)}")
    assert mine == theirs
    assert len(notes) == 1 and notes[0].path == "study.time" and "not an error estimate" in notes[0].message


@pytest.mark.slow
def test_k17_the_note_on_the_wall_heated_cube():
    notes = heat_step_notes(cube_result())
    print(f"K17 cube: {cube_result().summary()['heat_step_share']}; notes {len(notes)}")
    assert len(notes) == 1


def test_k17_no_note_and_null_without_phase_change():
    result = k10_result()
    print(f"K17 K10: {result.summary()['heat_step_share']}; notes {len(heat_step_notes(result))}")
    assert result.summary()["heat_step_share"] is None and heat_step_notes(result) == []


def test_k17_a_single_step_with_phase_change_has_s_1():
    result = run(Document.from_dict(k2_data(0, times=[0.0, K2["end"]])), verbose=False)
    share = result.summary()["heat_step_share"]
    print(f"K17 single step: {share}")
    assert share == {"share": 1.0, "step": 1, "time": K2["end"]}


@pytest.mark.parametrize("steps", [1, 3, 5, 10])
def test_k17_the_insulated_aluminium_and_wax_box_has_a_defined_share(steps, tmp_path):
    result = solved(("box", steps), lambda: aluminium_wax_box(steps))
    share = result.summary()["heat_step_share"]
    folder = result.save(tmp_path / "out")
    stored = np.asarray(result.solved.stored_heat)
    print(f"K17 box, {steps} step(s): S {share}; stored heat moves by {np.ptp(stored):.3g} J of {np.abs(stored).max():.3g} J; "
          f"melted share {result.summary()['melted_share']['values'][-1]:.3g}")
    assert share is not None and np.isfinite(share["share"]) and 0.0 < share["share"] <= 1.0
    assert share == fields_share(folder)
    if steps == 1:
        assert share["share"] == 1.0


def test_k17_a_run_that_heats_then_cools_keeps_s_at_most_1(tmp_path):
    data = k3_data(64)
    times = [1100.0 * k / 40 for k in range(41)]
    data["study"] = _times(times)
    wall = [NEUMANN["Ti"]] + [NEUMANN["Tw"]] * 19 + [NEUMANN["Ti"]] * 21          # back to 263.15 K from the 21st time
    data["physics"]["pc"]["prescribed_temperature"]["z0"] = {"unit": "K", "values": wall}
    result = run(Document.from_dict(data), verbose=False)
    share = result.summary()["heat_step_share"]
    stored = np.asarray(result.solved.stored_heat)
    theirs = fields_share(result.save(tmp_path / "out"))
    print(f"K17 heat then cool: S {share}; from fields.npz {theirs}; stored heat {stored[0]:.4g} -> max "
          f"{stored.max():.4g} -> {stored[-1]:.4g} J")
    assert share is not None and 0.0 < share["share"] <= 1.0 and share == theirs
