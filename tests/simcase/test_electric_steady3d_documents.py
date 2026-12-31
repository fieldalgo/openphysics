# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``electric.steady3d``: steady electric conduction on a ``3d`` geometry component.

The type is the conduction of ``joule.steady3d`` alone: the same mesh, the same fixed potentials and the same call
of ``galerkin.electric3d.solve_steady_electric_3d``, with no heat solve.

Pre-registered checks (fixed before the type was written; docs/packages/simcase/electric_steady3d.md):

- ES1: on five mesh routes (two extruded layers, two meshloom boxes, a via in a slab, a coaxial annulus, a spherical
  shell) the ten saved arrays equal those of a ``joule.steady3d`` document with the same geometry, materials,
  potentials and mesh block bit for bit (SHA-256), and the terminal currents and powers are equal as floats; also
  with ``preconditioner`` given, on a small model (factorized) and on one of 14,739 nodes (solved by iteration).
- ES2: ``simcase.run`` equals ``solve_steady_electric_3d`` called directly with the same arguments, bit for bit, and
  so does ``solve_joule3d`` on the built mesh and on that mesh read back by ``mesh3d_from_arrays``.
- ES3: cases P1 holds exactly, on the extrude and the meshloom route at h = 0.02, 0.01 and 0.005 m: a uniform bar
  (0.05 m x 0.05 m x 0.2 m, 10 S/m, 2 V), two materials in series (0.12 m of 10 S/m, 0.08 m of 0.5 S/m) and, on the
  meshloom route, two in parallel. Potential ``max |V_h - V| / V0 <= 1e-10`` (in series also at the interface);
  the current density and the Joule power density of every tetrahedron (each material's own), the current, the
  power and the resistance within 1e-9 relative.
- ES4: a spherical shell, a = 0.4 m, b = 1 m, 10 S/m, 1 V: ``V = V0 (1/r - 1/b) / (1/a - 1/b)`` and
  ``I = 4 pi sigma V0 / (1/a - 1/b)`` = 83.77580409572782 A. At h = 0.2, 0.1 and 0.05 m the relative L2 error of the
  potential and the relative error of the current decrease, the observed order of each on the last pair is at least
  1.5, and the current is within 5e-3 at h = 0.05 m. (A coaxial annulus on the general curved route is not gated: its
  observed orders were 1.4 to 1.8 before the type was written.)
- ES5: refusals in words with code and path: those of ``joule.steady3d`` with the type's name, and the keys of the
  heat solve, each by name.
- ES6: for the same problem the notes that belong to the conduction and to the mesh are those of ``joule.steady3d``
  (code and path); none belongs to a heat solve.
- ES7: the saved result: four files, the summary's identifiers and keys, the arrays under ``joule.steady3d``'s names.
"""

import copy
import hashlib
import io
import json
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import (Document, DocumentError, build_joule3d_mesh, mesh3d_from_arrays, mesh3d_to_arrays,  # noqa: E402
                     run, solve_joule3d)

from shared_meshes import shared_meshes  # noqa: E402,F401  (the runs differ in physics, not in shape)

ELECTRIC, JOULE = "electric.steady3d", "joule.steady3d"
ARRAYS = ("node_coordinates", "tetrahedra", "tetrahedron_regions", "electric_potential", "electric_field",
          "current_density", "electrical_conductivity", "joule_power_density", "electric_prescribed_node_ids",
          "prescribed_electric_potential")
LENGTH, SIDE = 0.2, 0.05
BAR = {"xmin": 0, "xmax": SIDE, "ymin": 0, "ymax": SIDE, "zmin": 0, "zmax": LENGTH}
AROUND = {"xmin": -1.2, "xmax": 1.2, "ymin": -1.2, "ymax": 1.2}


def doc(features, sigma, potentials, h, domain, kind=ELECTRIC, background=None, **entry):
    """A document of ``kind`` in metres; as ``joule.steady3d`` it also holds the heat keys that type needs."""
    joule = kind == JOULE
    physics = {"type": kind, "prescribed_electric_potential": {k: f"{v!r} V" for k, v in potentials.items()}, **entry}
    if joule:
        physics["prescribed_temperature"] = {k: "300 K" for k in potentials}
    return {"openphysics": "0.3", "name": "Conduction check",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "m", "domain": domain,
                "background": {"material": background}, "features": features}}},
            "materials": {m: {"electrical_conductivity": f"{s!r} S/m",
                              **({"thermal_conductivity": "1 W/(m K)"} if joule else {})} for m, s in sigma.items()},
            "physics": {"dc": physics}, "mesh": {"element_size": f"{h!r} m"}}


def layers(*parts):
    return [{"name": "stack", "type": "layers", "z0": 0,
             "layers": [{"name": name, "thickness": thickness, "material": name} for name, thickness in parts]}]


def boxes(*parts):
    """Boxes along z, or side by side in x when a part gives ``x``."""
    out, z = [], 0.0
    for name, thickness, *x in parts:
        if x:
            out.append({"name": name, "type": "box", "xmin": x[0][0], "xmax": x[0][1], "ymin": 0, "ymax": SIDE,
                        "zmin": 0, "zmax": LENGTH, "material": name})
        else:
            out.append({"name": name, "type": "box", "xmin": 0, "xmax": SIDE, "ymin": 0, "ymax": SIDE, "zmin": z,
                        "zmax": z + thickness, "material": name})
            z += thickness
    return out


SHELL = [{"name": "ring", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 1.0, "material": "m"},
         {"name": "bore", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 0.4, "material": None}]
#: label -> the arguments of ``doc`` (features, sigma, potentials, h, domain) and its keywords
ROUTES = {
    "extrude, two layers": ((layers(("a", 0.12), ("b", 0.08)), {"a": 10.0, "b": 0.5}, {"z0": 2.0, "z1": 0.0}, 0.01,
                             BAR), {}),
    "meshloom, two boxes": ((boxes(("a", 0.12), ("b", 0.08)), {"a": 10.0, "b": 0.5}, {"z0": 2.0, "z1": 0.0}, 0.01,
                             BAR), {}),
    "builder, a via in a slab": (([{"name": "via", "type": "cylinder", "cx": 0, "cy": 0, "r": 0.3, "zmin": 0,
                                    "zmax": 1, "material": "cu"}], {"slab": 1.0, "cu": 100.0},
                                  {"z0": 1.0, "z1": 0.0}, 0.15,
                                  {"xmin": -1, "xmax": 1, "ymin": -1, "ymax": 1, "zmin": 0, "zmax": 1}),
                                 {"background": "slab"}),
    "curved, a coaxial annulus": (([{"name": "ring", "type": "cylinder", "cx": 0, "cy": 0, "r": 1.0, "zmin": 0,
                                     "zmax": 0.5, "material": "m"},
                                    {"name": "bore", "type": "cylinder", "cx": 0, "cy": 0, "r": 0.2, "zmin": 0,
                                     "zmax": 0.5, "material": None}], {"m": 10.0},
                                   {"bore.side": 1.0, "ring.side": 0.0}, 0.2, {**AROUND, "zmin": 0, "zmax": 0.5}),
                                  {}),
    "builder, a spherical shell": ((SHELL, {"m": 10.0}, {"bore.surface": 1.0, "ring.surface": 0.0}, 0.2,
                                    {**AROUND, "zmin": -1.2, "zmax": 1.2}), {}),
}
MESH_ROUTE = {"extrude, two layers": "extrude", "meshloom, two boxes": "meshloom",
              "builder, a via in a slab": "builder", "curved, a coaxial annulus": "meshloom",
              "builder, a spherical shell": "builder"}


def solved(document):
    return run(Document.from_dict(copy.deepcopy(document)), verbose=False)


def _sha(array):
    array = np.ascontiguousarray(np.asarray(array))
    return hashlib.sha256(str(array.dtype).encode() + str(array.shape).encode() + array.tobytes()).hexdigest()


def _codes(exc):
    found = getattr(exc, "diagnostics", None) or [exc]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}


def _refused(document):
    with pytest.raises(DocumentError) as err:
        solved(document)
    return err.value


def _npz(arrays):
    buf = io.BytesIO()
    np.savez(buf, **arrays)
    buf.seek(0)
    with np.load(buf, allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


# ----------------------------------------------------------------------------- ES1

@pytest.mark.parametrize("label", list(ROUTES))
def test_es1_the_arrays_are_joule_steady3d_s_electric_arrays_bit_for_bit(label):
    args, named = ROUTES[label]
    ours, joule = solved(doc(*args, **named)), solved(doc(*args, kind=JOULE, **named))
    assert ours.route == joule.route == MESH_ROUTE[label]
    a, b = ours.arrays(), joule.arrays()
    assert tuple(a) == ARRAYS and tuple(b)[:len(ARRAYS)] == ARRAYS
    assert {name: _sha(a[name]) for name in ARRAYS} == {name: _sha(b[name]) for name in ARRAYS}
    assert ours.inward_current == joule.inward_current and list(ours.inward_current) == list(joule.inward_current)
    ob, jb = ours.balance(), joule.balance()
    assert list(ob) == [key for key in jb if key in ob]                    # the electric keys, in joule's order
    assert ob == {key: jb[key] for key in ob}
    assert float(ours.electric.joule_power) == float(joule.electric.joule_power) > 0


def test_es1_also_with_a_preconditioner():
    args, named = ROUTES["meshloom, two boxes"]
    ours = solved(doc(*args, preconditioner="diagonal", **named))
    joule = solved(doc(*args, kind=JOULE, preconditioner="diagonal", **named))
    assert {name: _sha(ours.arrays()[name]) for name in ARRAYS} == {name: _sha(joule.arrays()[name]) for name in ARRAYS}
    assert ours.summary()["solver"] == {"requested": "diagonal", "electric": joule.summary()["solver"]["electric"]}
    assert "solver" not in solved(doc(*args, **named)).summary()


def test_es1_also_when_the_iteration_solves(monkeypatch):
    """Above 10,000 free potentials the key is honoured: the iteration solves, as it does for joule.steady3d. Without the key
    it is this bar's default, which the log names and the summary does not."""
    args, _named = ROUTES["extrude, two layers"]
    fine = (*args[:3], 0.004, args[4])                                      # 14,739 nodes
    ours = solved(doc(*fine, preconditioner="diagonal"))
    joule = solved(doc(*fine, kind=JOULE, preconditioner="diagonal"))
    used = ours.summary()["solver"]["electric"]
    assert used["preconditioner"] == "diagonal" and used["factorized"] is False and used["iterations"] > 0
    assert used == joule.summary()["solver"]["electric"]
    mine = {name: _sha(ours.arrays()[name]) for name in ARRAYS}
    assert mine == {name: _sha(joule.arrays()[name]) for name in ARRAYS}
    default = solved(doc(*fine))
    assert _sha(default.arrays()["electric_potential"]) == mine["electric_potential"] and "solver" not in default.summary()
    assert f"electric solve: {used['iterations']} iteration(s), preconditioner diagonal" in default.log
    monkeypatch.setattr("galerkin.electric3d.DEFAULT_PRECONDITIONER", None)
    factorized = solved(doc(*fine))
    assert not any("electric solve" in line for line in factorized.log)
    assert _sha(factorized.arrays()["electric_potential"]) != mine["electric_potential"]
    assert float(np.max(np.abs(factorized.electric_potential - ours.electric_potential))) <= 1e-8 * 2.0


# ----------------------------------------------------------------------------- ES2

@pytest.mark.parametrize("label", ["extrude, two layers", "builder, a via in a slab"])
def test_es2_run_equals_the_engine_called_directly_and_the_solve_on_a_given_mesh(label, monkeypatch):
    from galerkin.electric3d import solve_steady_electric_3d
    from simcase import thermal3d as t3, thermal3d_natural
    args, named = ROUTES[label]
    data = doc(*args, **named)
    ours = solved(data)
    read = Document.from_dict(copy.deepcopy(data))
    read.validate()
    mesh, _route, built = t3.build(read)
    terminals = {k: thermal3d_natural.selection_faces(read, mesh, built, k) for k in args[2]}
    direct = solve_steady_electric_3d(
        thermal3d_natural.tagged(mesh, terminals),
        electrical_conductivity={r: args[1][m] for r, m in t3._region_materials(read, mesh).items()},
        prescribed_electric_potential=dict(args[2]))
    for name in ("electric_potential", "electric_field", "current_density", "electrical_conductivity",
                 "joule_power_density"):
        assert _sha(np.asarray(getattr(direct, name), dtype=float)) == _sha(ours.arrays()[name]), name
    assert dict(direct.inward_current) == ours.inward_current
    built_mesh = build_joule3d_mesh(copy.deepcopy(data))
    back = mesh3d_from_arrays(_npz(mesh3d_to_arrays(built_mesh, data)), copy.deepcopy(data))

    def no_mesh(*_args, **_named):
        raise AssertionError("solve_joule3d built a mesh; it solves on the mesh it is given")
    monkeypatch.setattr(t3, "build", no_mesh)
    for given in (built_mesh, back):
        again = solve_joule3d(Document.from_dict(copy.deepcopy(data)), given, verbose=False)
        assert {name: _sha(again.arrays()[name]) for name in ARRAYS} == {name: _sha(ours.arrays()[name])
                                                                       for name in ARRAYS}
        assert {k: v for k, v in again.summary().items() if k != "timing"} == \
            {k: v for k, v in ours.summary().items() if k != "timing"}


# ----------------------------------------------------------------------------- ES3

def _exact_checks(r, potential, current, area):
    """Largest relative errors of a run against a potential V(z) and the current along z through ``area``."""
    e = r.electric
    volts = float(max(r.electric_inputs["prescribed_electric_potential"].values()))
    z = np.asarray(r.mesh.nodes)[:, 2]
    assert float(np.max(np.abs(np.asarray(e.electric_potential) - potential(z)))) / volts <= 1e-10
    key = next(iter(r.inward_current))
    assert r.inward_current[key] == pytest.approx(current, rel=1e-9)
    assert float(e.joule_power) == pytest.approx(volts * current, rel=1e-9)
    assert float(e.inward_electric_power) == pytest.approx(volts * current, rel=1e-9)
    assert r.balance()["resistance"] == pytest.approx(volts / current, rel=1e-9)
    assert abs(r.balance()["current_imbalance"]) <= 1e-9 * current
    return e


def _per_tetrahedron(r, by_region):
    """The value of each tetrahedron's region (a region carries its feature's name)."""
    assert set(r.mesh.region_names) == set(by_region)
    return np.array([by_region[name] for name in r.mesh.region_names])[np.asarray(r.mesh.regions)]


@pytest.mark.parametrize("h", [0.02, 0.01, 0.005])
@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_es3_a_uniform_bar_is_exact(route, h):
    features = layers(("rod", LENGTH)) if route == "extrude" else boxes(("rod", LENGTH))
    r = solved(doc(features, {"rod": 10.0}, {"z0": 2.0, "z1": 0.0}, h, BAR))
    assert r.route == route
    current = 10.0 * SIDE * SIDE * 2.0 / LENGTH                      # 0.25 A
    e = _exact_checks(r, lambda z: 2.0 * (1 - z / LENGTH), current, SIDE * SIDE)
    density, heat = current / (SIDE * SIDE), 10.0 * (2.0 / LENGTH) ** 2
    assert float(np.max(np.abs(np.asarray(e.current_density)[:, 2] - density))) <= 1e-9 * density
    assert float(np.max(np.abs(np.asarray(e.current_density)[:, :2]))) <= 1e-9 * density
    assert float(np.max(np.abs(np.asarray(e.joule_power_density) - heat))) <= 1e-9 * heat


@pytest.mark.parametrize("h", [0.02, 0.01, 0.005])
@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_es3_two_materials_in_series_are_exact(route, h):
    parts = (("a", 0.12), ("b", 0.08))
    r = solved(doc(layers(*parts) if route == "extrude" else boxes(*parts), {"a": 10.0, "b": 0.5},
                   {"z0": 2.0, "z1": 0.0}, h, BAR))
    assert r.route == route
    area = SIDE * SIDE
    current = 2.0 / (0.12 / (10.0 * area) + 0.08 / (0.5 * area))      # 0.02906976744186047 A
    interface = 2.0 - current * 0.12 / (10.0 * area)                  # 1.8604651162790697 V

    def potential(z):
        return np.where(z <= 0.12, 2.0 - (2.0 - interface) * z / 0.12, interface * (LENGTH - z) / 0.08)
    e = _exact_checks(r, potential, current, area)
    z = np.asarray(r.mesh.nodes)[:, 2]
    on = np.isclose(z, 0.12, rtol=0, atol=1e-12)
    assert on.sum() >= 4 and float(np.max(np.abs(np.asarray(e.electric_potential)[on] - interface))) <= 2e-10
    assert float(np.max(np.abs(np.asarray(e.current_density)[:, 2] - current / area))) <= 1e-9 * current / area
    assert float(np.max(np.abs(np.asarray(e.current_density)[:, :2]))) <= 1e-9 * current / area
    heat = (current / area) ** 2 / _per_tetrahedron(r, {"a": 10.0, "b": 0.5})           # J^2 / sigma of the region
    assert float(np.max(np.abs(np.asarray(e.joule_power_density) - heat) / heat)) <= 1e-9


@pytest.mark.parametrize("h", [0.02, 0.01, 0.005])
def test_es3_two_materials_in_parallel_are_exact(h):
    half = SIDE / 2
    r = solved(doc(boxes(("a", LENGTH, (0, half)), ("b", LENGTH, (half, SIDE))), {"a": 10.0, "b": 0.5},
                   {"z0": 2.0, "z1": 0.0}, h, BAR))
    assert r.route == "meshloom"
    current = 2.0 / LENGTH * (10.0 + 0.5) * half * SIDE
    e = _exact_checks(r, lambda z: 2.0 * (1 - z / LENGTH), current, SIDE * SIDE)
    sigma = _per_tetrahedron(r, {"a": 10.0, "b": 0.5})
    density, heat = sigma * 2.0 / LENGTH, sigma * (2.0 / LENGTH) ** 2               # each material carries its own
    assert float(np.max(np.abs(np.asarray(e.current_density)[:, 2] - density) / density)) <= 1e-9
    assert float(np.max(np.abs(np.asarray(e.current_density)[:, :2]))) <= 1e-9 * float(density.min())
    assert float(np.max(np.abs(np.asarray(e.joule_power_density) - heat) / heat)) <= 1e-9


# ----------------------------------------------------------------------------- ES4

def _l2(mesh, values, exact):
    """(error, size) in L2 of a nodal P1 field against ``exact``, by the 4-point rule of degree 2 on each
    tetrahedron."""
    a, b = 0.5854101966249685, 0.1381966011250105
    x = np.asarray(mesh.nodes)[np.asarray(mesh.tets)]
    v = np.asarray(values)[np.asarray(mesh.tets)]
    volume = np.abs(np.linalg.det(x[:, 1:] - x[:, :1])) / 6
    error = size = 0.0
    for weights in np.array([[a, b, b, b], [b, a, b, b], [b, b, a, b], [b, b, b, a]]):
        points = np.einsum("i,tij->tj", weights, x)
        error += float(volume @ (v @ weights - exact(points)) ** 2) / 4
        size += float(volume @ exact(points) ** 2) / 4
    return math.sqrt(error), math.sqrt(size)


def test_es4_a_spherical_shell_converges(record_property):
    inner, outer, sigma, volts = 0.4, 1.0, 10.0, 1.0
    current = 4 * math.pi * sigma * volts / (1 / inner - 1 / outer)
    assert current == pytest.approx(83.77580409572782, rel=1e-14)

    def exact(points):
        return volts * (1 / np.linalg.norm(points, axis=1) - 1 / outer) / (1 / inner - 1 / outer)
    sizes, field, flow = (0.2, 0.1, 0.05), [], []
    for h in sizes:
        r = solved(doc(SHELL, {"m": sigma}, {"bore.surface": volts, "ring.surface": 0.0}, h,
                       {**AROUND, "zmin": -1.2, "zmax": 1.2}))
        error, size = _l2(r.mesh, r.electric_potential, exact)
        field.append(error / size)
        flow.append(abs(r.inward_current["bore.surface"] - current) / current)
    orders = [math.log2(e[1] / e[2]) for e in (field, flow)]
    record_property("es4_l2_errors", field)
    record_property("es4_current_errors", flow)
    record_property("es4_orders_on_the_last_pair", orders)
    print(f"ES4: L2 {field}, current {flow}; orders on the last pair {orders}")
    assert field[0] > field[1] > field[2] and flow[0] > flow[1] > flow[2]
    assert min(orders) >= 1.5
    assert flow[2] <= 5e-3


# ----------------------------------------------------------------------------- ES5

def strip(**entry):
    return doc(layers(("rod", LENGTH)), {"rod": 10.0}, {"z0": 2.0, "z1": 0.0}, 0.02, BAR, **entry)


@pytest.mark.parametrize("key,value", [
    ("prescribed_temperature", {"z0": "300 K"}), ("inward_heat_flux", {"z1": "5 W/m^2"}),
    ("convection", {"z1": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}),
    ("initial_temperature", "300 K"), ("iteration", {"temperature_tolerance": "1e-6 K"})])
def test_es5_a_key_of_the_heat_solve_is_refused_by_name(key, value):
    exc = _refused(strip(**{key: value}))
    assert ("E-CONTRACT", f"physics.dc.{key}") in _codes(exc), _codes(exc)
    assert (f"physics.dc.{key}: electric.steady3d solves the conduction only and takes no {key}; joule.steady3d "
            "solves the conduction and the heat") in str(exc), str(exc)


@pytest.mark.parametrize("key,value,code,words", [
    ("thermal_conductivity", "2 W/(m K)", "E-CONTRACT",
     "electric.steady3d solves the conduction only and reads no thermal_conductivity"),
    ("heat_source_density", "5 W/m^3", "E-CONTRACT",
     "electric.steady3d solves the conduction only: it has no heat equation and takes no heat_source_density"),
    ("electrical_conductivity", "10 S/m", "E-CONTRACT",
     "electric.steady3d takes electrical_conductivity from materials.<m>"),
    ("inward_current", {"z0": "1 A"}, "E-KEY-UNKNOWN",
     "a terminal total is not supported; every outer face without a fixed potential is electrically insulating"),
    ("inward_current_density", {"z0": "1 A/m^2"}, "E-KEY-UNKNOWN",
     "electric.steady3d does not take inward_current_density yet; every outer face without a fixed potential is "
     "electrically insulating"),
    ("bogus", 1, "E-KEY-UNKNOWN", 'unknown key "bogus" in physics.dc')])
def test_es5_other_keys_of_the_entry(key, value, code, words):
    exc = _refused(strip(**{key: value}))
    assert (code, f"physics.dc.{key}") in _codes(exc), _codes(exc)
    assert words in str(exc), str(exc)


def _changed(change):
    data = strip()
    change(data)
    return data


@pytest.mark.parametrize("change,code,path,words", [
    (lambda d: d["physics"]["dc"].pop("prescribed_electric_potential"), "E-KEY-MISSING",
     "physics.dc.prescribed_electric_potential", "physics.dc needs prescribed_electric_potential"),
    (lambda d: d["physics"]["dc"].update(prescribed_electric_potential={}), "E-KEY-MISSING",
     "physics.dc.prescribed_electric_potential",
     "an electric conduction document needs a fixed potential on at least one outer face"),
    (lambda d: d["physics"]["dc"]["prescribed_electric_potential"].update(nowhere="1 V"), "E-SELECTION-UNKNOWN",
     "physics.dc.prescribed_electric_potential.nowhere",
     "no tag of that name on the extrude route; expected one of left, right, bottom, top, z0, z1"),
    (lambda d: d["physics"]["dc"]["prescribed_electric_potential"].update(left="1 V"), "E-CONTRACT",
     "physics.dc.prescribed_electric_potential.left", "z0 and left share nodes; choose faces that do not touch."),
    (lambda d: d["materials"]["rod"].pop("electrical_conductivity"), "E-PROPERTY-MISSING",
     "materials.rod.electrical_conductivity",
     "Electrical conductivity is missing for rod; electric.steady3d needs it (an insulator takes a small positive "
     "value)."),
    (lambda d: d["materials"]["rod"].update(electrical_conductivity="0 S/m"), "E-DOMAIN", "physics.dc",
     "the electric.steady3d solve needs a finite positive value here"),
    (lambda d: d["materials"]["rod"].update(electrical_conductivity={
        "model": "linear_resistivity", "reference_conductivity": "10 S/m", "reference_temperature": "300 K",
        "resistivity_temperature_coefficient": "0.004 1/K", "valid": {"temperature": ["200 K", "600 K"]}}),
     "E-CONTRACT", "materials.rod.electrical_conductivity", "a conductivity model needs an evaluation temperature"),
    (lambda d: d.update(results={"plots": True}), "E-CONTRACT", "results.plots",
     "electric.steady3d is headless; plots=true is not supported"),
    (lambda d: d.update(study={"type": "sweep", "parameter": "physics.dc.prescribed_electric_potential.z0",
                               "values": {"unit": "V", "values": [1, 2]}}),
     "E-CONTRACT", "study.type", 'study: electric.steady3d supports only {"type": "single"}'),
    (lambda d: d.update(study={"type": "transient", "time": {"unit": "s", "values": [0, 1]}}),
     "E-CONTRACT", "study.type", 'study: electric.steady3d supports only {"type": "single"}'),
    (lambda d: d["mesh"].update(element_count_limit=10), "E-MESH-ESTIMATE", "mesh.element_count_limit",
     "the limit is 10"),
    (lambda d: d["geometry"]["components"]["c"].update(dimension="2d"), "E-CONTRACT",
     "geometry.components.c.dimension", "electric.steady3d takes a 3d component; 2d regions take electric.steady2d"),
    (lambda d: d.update(openphysics="0.2"), "E-FORMAT", "openphysics",
     'electric.steady3d reads format 0.3 documents only ("openphysics": "0.3")'),
])
def test_es5_refusals_of_joule_steady3d_with_this_type_s_name(change, code, path, words):
    exc = _refused(_changed(change))
    assert (code, path) in _codes(exc), _codes(exc)
    assert words in str(exc), str(exc)


def test_es5_a_connected_group_without_a_fixed_potential_and_an_inner_face():
    two = [{"name": "a", "type": "box", "xmin": 0, "xmax": 0.02, "ymin": 0, "ymax": SIDE, "zmin": 0, "zmax": LENGTH,
            "material": "m"},
           {"name": "b", "type": "box", "xmin": 0.03, "xmax": SIDE, "ymin": 0, "ymax": SIDE, "zmin": 0,
            "zmax": LENGTH, "material": "m"}]
    exc = _refused(doc(two, {"m": 10.0}, {"a.z0": 1.0, "a.z1": 0.0}, 0.02, BAR))
    assert ("E-CONTRACT", "physics.dc.prescribed_electric_potential") in _codes(exc), _codes(exc)
    assert "the connected group of regions b has no fixed potential." in str(exc), str(exc)
    args, named = ROUTES["meshloom, two boxes"]
    inner = doc(args[0], args[1], {"z0": 2.0, "a.z1": 0.0}, *args[3:], **named)
    exc = _refused(inner)
    assert ("E-CONTRACT", "physics.dc.prescribed_electric_potential.a.z1") in _codes(exc), _codes(exc)
    assert "Fixed potential needs an outer face; a.z1 is inside." in str(exc), str(exc)


# ----------------------------------------------------------------------------- ES6

HEAT_CODES = {"W-SOURCE-RESOLUTION", "W-CONDUCTIVITY-RESOLUTION", "W-THERMAL-RUNAWAY", "W-CONVECTION-CORNER",
              "I-VERY-HOT"}


def _notes(r, electric_only):
    """(code, path) of a run's notes; of a Joule run only those of the conduction and of the mesh."""
    out = set()
    for d in r.doc.diagnostics:
        if electric_only and (d.code in HEAT_CODES or ".prescribed_temperature" in (d.path or "")):
            continue
        out.add((d.code, d.path))
    return out


@pytest.mark.parametrize("label", list(ROUTES))
def test_es6_the_notes_of_the_conduction_and_of_the_mesh_are_joule_steady3d_s(label):
    args, named = ROUTES[label]
    ours, joule = solved(doc(*args, **named)), solved(doc(*args, kind=JOULE, **named))
    assert _notes(ours, False) == _notes(joule, True)
    assert not {code for code, _path in _notes(ours, False)} & HEAT_CODES
    assert all(".prescribed_temperature" not in (path or "") for _code, path in _notes(ours, False))


def test_es6_equal_potentials_and_an_unused_property_are_noted():
    r = solved(doc(layers(("rod", LENGTH)), {"rod": 10.0}, {"z0": 1.0, "z1": 1.0}, 0.02, BAR))
    notes = {d.code: d for d in r.doc.diagnostics}
    assert notes["I-NO-CURRENT"].path == "physics.dc.prescribed_electric_potential"
    assert str(notes["I-NO-CURRENT"].message) == "Every fixed potential is 1 V: no current flows."
    assert float(r.electric.joule_power) == 0.0 and "resistance" not in r.balance()
    with_k = strip()
    with_k["materials"]["rod"]["thermal_conductivity"] = "2 W/(m K)"
    assert ("I-UNUSED-PROPERTY", "materials.rod.thermal_conductivity") in _notes(solved(with_k), False)
    assert "I-UNUSED-PROPERTY" not in {code for code, _path in _notes(solved(strip()), False)}
    assert {(d.code, d.path) for d in solved(strip()).doc.diagnostics} == {
        ("I-DEFAULT-BOUNDARY", f"physics.dc.prescribed_electric_potential.{side}")
        for side in ("left", "right", "bottom", "top")}


# ----------------------------------------------------------------------------- ES7

def test_es7_the_result_saves_under_joule_steady3d_s_names(tmp_path):
    r = solved(strip())
    out = r.save(tmp_path / "out")
    assert sorted(p.name for p in out.iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["physics_type"] == "electric.steady3d"
    assert summary["result_format"] == r.result_format == "electric.steady3d-result-v1"
    assert summary["field_layout"] == r.field_layout == "electric3d-p1-node-tet-regions-v1"
    assert list(summary) == [
        "name", "physics_name", "physics_type", "result_format", "field_layout", "diagnostics", "defaults_applied",
        "resolved_inputs", "extent", "timing", "field_units", "field_locations", "field_shapes", "field_components",
        "mesh_route", "region_names", "regions", "materials", "current_sign", "mesh", "study",
        "prescribed_electric_potential", "electric_prescribed_nodes", "balance"]
    assert list(summary["balance"]) == [
        "inward_current", "current_imbalance", "potential_difference", "resistance", "inward_electric_power",
        "joule_power", "electric_power_imbalance", "minimum_electric_potential", "maximum_electric_potential"]
    assert summary["balance"]["inward_current"]["z0"] == {"value": pytest.approx(0.25, rel=1e-12), "unit": "A"}
    assert summary["balance"]["resistance"] == {"value": pytest.approx(8.0, rel=1e-12), "unit": "Ohm"}
    assert summary["current_sign"].startswith("inward_current: the current into the model")
    assert list(summary["regions"]["rod"]) == ["material", "tetrahedra", "volume", "electrical_conductivity"]
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert tuple(f.files)[:len(ARRAYS)] == ARRAYS
        assert set(f.files) - set(ARRAYS) == {"result_format", "field_layout", "metadata_json"}
        assert str(f["result_format"]) == "electric.steady3d-result-v1"
        assert f["joule_power_density"].shape == (r.mesh.num_tets,) and f["electric_field"].shape[1] == 3
    log = (out / "log.txt").read_text(encoding="utf-8")
    assert "physics dc: steady electric conduction on a 3d component" in log
    assert "other exterior faces electrically insulating" in log and "thermally" not in log
    assert "result: electric.steady3d-result-v1; layout: electric3d-p1-node-tet-regions-v1" in log
    assert "inward_current z0 0.25 A, z1 -0.25 A" in log and "joule_power 0.5 W; inward_electric_power 0.5 W" in log
    assert not hasattr(r, "temperature")
    from simcase.registry import kind_of_type
    assert isinstance(r, kind_of_type("electric.steady3d").result_types)
