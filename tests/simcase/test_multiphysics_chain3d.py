# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The 3D chain of a multiphysics document: ``electric.steady3d`` -> ``thermal.steady3d`` -> ``mechanics.thermoelastic3d``.

One way, on one mesh: the Joule power density of each tetrahedron heats the heat solve, and the node temperature
strains the structure. Each member is solved by its own kind on the mesh its kind builds, and each link is carried by
``galerkin.coupling.transfer`` (``same_mesh``).

Pre-registered checks (fixed before the chain was written; docs/packages/simcase/multiphysics_document.md):

- MC1: the electric and heat members equal a ``joule.steady3d`` document with the same geometry, materials,
  conditions and mesh block bit for bit (potential, Joule power density, temperature), on the extrude and the
  meshloom route at three sizes, and on a bar of two materials.
- MC2: the heat and structure members equal a ``mechanics.thermoelastic3d`` document that gives the same heat as one
  uniform ``heat_source_density``: temperature within 1e-12 K, displacement within 1e-12 of the largest, stress
  within 1e-9 of the largest. Not bit for bit: the bundled kind hands the solver one number, the chain one value per
  tetrahedron. With two materials the twin gives one source per region (1e-10 K, 1e-10, 1e-9). The same limits hold
  with an ``orthotropic`` record, which the structure member alone reads.
- MC3: closed forms of a uniform bar. Exactly: the linear potential, the uniform Joule power density, the power and
  the heat balance. By convergence at h = 2.5, 1.25 and 0.625 mm: the axial reaction of a bar held between two walls
  (E alpha A sigma V^2 / (12 k) = 1000 N); with one end convecting, the temperature; with six faces on rollers, the
  displacement and the stress.
- MC4: the chain goes through the shared layer: two calls of ``galerkin.coupling.transfer``, each field with its
  unit and location, each record with its signature match and the exact identity.
- MC5: refusals in words with code and path, before any mesh is built.
- MC6: the warnings of the bundled kinds reach the chain's document under the same codes; a chain solved finely
  carries no warning the bundled kinds do not. Added after review: the check of a coupled source leaves out what it
  does not know (a face that radiates, a conductivity by direction), and the warning of stiff linear tetrahedra names
  no key the coupled structure refuses.
- MC7: the mesh limit refuses a member where it refuses the member's own document; the saved result; a run leaves
  the document's views as they were; what the structure's hook refuses; a structure member that no link feeds.
"""

import copy
import functools
import hashlib
import json
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402

ENVELOPE = "0.3/multiphysics.1"
LENGTH, WIDTH, HEIGHT = 0.02, 0.01, 0.005          # m: the bar, along z
AREA = WIDTH * HEIGHT
SIGMA, VOLTS, K = 1e5, 0.1, 10.0                   # S/m, V, W/(m K)
E, ALPHA, T0 = 2e11, 1.2e-5, 300.0                 # Pa, 1/K, K
SOURCE = SIGMA * (VOLTS / LENGTH) ** 2             # W/m^3: 2.5e6
SIZES = (0.0025, 0.00125, 0.000625)
DOMAIN = {"xmin": 0, "xmax": WIDTH, "ymin": 0, "ymax": HEIGHT, "zmin": 0, "zmax": LENGTH}
ELECTRIC = {"type": "electric.steady3d", "prescribed_electric_potential": {"z0": f"{VOLTS!r} V", "z1": "0 V"}}
HEAT = {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K", "z1": "300 K"}}
#: a bar held between two walls: both ends and two sides on rollers
WALLS = {"z0": "roller", "z1": "roller", "x0": "roller", "y0": "roller"}
EXTRUDE_NAMES = {"x0": "left", "x1": "right", "y0": "bottom", "y1": "top"}


def _base(route, h):
    if route == "extrude":
        features = [{"name": "stack", "type": "layers", "z0": 0,
                     "layers": [{"name": "bar", "thickness": LENGTH, "material": "bar"}]}]
    else:
        features = [{"name": "bar", "type": "box", "xmin": 0, "xmax": WIDTH, "ymin": 0, "ymax": HEIGHT, "zmin": 0,
                     "zmax": LENGTH, "material": "bar"}]
    return {"name": "Chain check",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "m", "domain": dict(DOMAIN),
                "background": {"material": None}, "features": features}}},
            "mesh": {"element_size": f"{h!r} m"}}


def _material(nu):
    return {"electrical_conductivity": f"{SIGMA!r} S/m", "thermal_conductivity": f"{K!r} W/(m K)",
            "youngs_modulus": f"{E!r} Pa", "poisson_ratio": nu, "linear_expansion_coefficient": f"{ALPHA!r} 1/K"}


def _named(table, route):
    """A table of faces on a route: the extrude route names the four sides."""
    return {(EXTRUDE_NAMES.get(k, k) if route == "extrude" else k): v for k, v in table.items()}


def chain(route="extrude", h=0.0025, nu=0.0, supports=WALLS, heat=HEAT):
    """The three members and the two links."""
    d = _base(route, h)
    d["openphysics"] = ENVELOPE
    d["materials"] = {"bar": _material(nu)}
    d["physics"] = {"dc": copy.deepcopy(ELECTRIC), "heat": copy.deepcopy(heat),
                    "structure": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": f"{T0!r} K",
                                  "supports": _named(supports, route)}}
    d["couplings"] = {"joule_heat": {"from": "dc.joule_power_density", "to": "heat.heat_source_density",
                                     "transfer": "same_mesh"},
                      "expansion": {"from": "heat.temperature", "to": "structure.temperature",
                                    "transfer": "same_mesh"}}
    return d


def joule(route, h):
    """The electric and heat members as one ``joule.steady3d`` document."""
    d = _base(route, h)
    d["openphysics"] = "0.3"
    d["materials"] = {"bar": {k: v for k, v in _material(0.0).items()
                              if k in ("electrical_conductivity", "thermal_conductivity")}}
    d["physics"] = {"joule": {**copy.deepcopy(HEAT), "type": "joule.steady3d",
                              "prescribed_electric_potential": ELECTRIC["prescribed_electric_potential"]}}
    return d


def thermoelastic(route, h, nu=0.0, supports=WALLS, heat=HEAT):
    """The heat and structure members as one ``mechanics.thermoelastic3d`` document, heated by the same watts."""
    d = _base(route, h)
    d["openphysics"] = "0.3"
    d["materials"] = {"bar": {k: v for k, v in _material(nu).items() if k != "electrical_conductivity"}}
    d["physics"] = {"solid": {**copy.deepcopy(heat), "type": "mechanics.thermoelastic3d",
                              "stress_free_temperature": f"{T0!r} K", "supports": _named(supports, route),
                              "heat_source_density": f"{SOURCE!r} W/m^3"}}
    return d


def solved(document):
    return run(Document.from_dict(copy.deepcopy(document)), verbose=False)


@functools.lru_cache(maxsize=None)
def _chain(route, h):
    return solved(chain(route, h))


@functools.lru_cache(maxsize=None)
def _joule(route, h):
    return solved(joule(route, h))


@functools.lru_cache(maxsize=None)
def _thermoelastic(route, h):
    return solved(thermoelastic(route, h))


def _sha(array):
    array = np.ascontiguousarray(np.asarray(array))
    return hashlib.sha256(str(array.dtype).encode() + str(array.shape).encode() + array.tobytes()).hexdigest()


def _refused(document):
    with pytest.raises(DocumentError) as err:
        solved(document)
    return err.value


def _errors(exc):
    found = getattr(exc, "diagnostics", None) or [exc]
    return [(getattr(d, "code", None), getattr(d, "path", None), str(getattr(d, "message", d))) for d in found
            if not str(getattr(d, "code", "")).startswith("I-")]


def _order(errors):
    return math.log2(errors[-2] / errors[-1])


# ----------------------------------------------------------------------------- MC1

@pytest.mark.parametrize("h", SIZES)
@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_mc1_the_electric_and_heat_members_are_joule_steady3d_bit_for_bit(route, h):
    ours, twin = _chain(route, h), _joule(route, h)
    dc, heat = ours.results["dc"], ours.results["heat"]
    assert dc.route == heat.route == twin.route == route
    assert (dc.mesh.num_nodes, dc.mesh.num_tets) == (twin.mesh.num_nodes, twin.mesh.num_tets)
    assert _sha(dc.electric_potential) == _sha(twin.electric_potential)
    assert _sha(dc.joule_power_density) == _sha(twin.joule_power_density)
    assert _sha(heat.temperature) == _sha(twin.temperature)
    assert dc.inward_current == twin.inward_current


def _two_layers(document, h=0.00125):
    """``document`` with the bar in two layers of two materials, 12 mm of ``a`` and 8 mm of ``b``."""
    d = copy.deepcopy(document)
    d["mesh"]["element_size"] = f"{h!r} m"
    d["geometry"]["components"]["c"]["features"] = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "a", "thickness": 0.012, "material": "a"}, {"name": "b", "thickness": 0.008, "material": "b"}]}]
    whole = d["materials"].pop("bar")
    scaled = {"electrical_conductivity": "4e4 S/m", "thermal_conductivity": "25.0 W/(m K)",
              "youngs_modulus": "7e10 Pa", "poisson_ratio": 0.25, "linear_expansion_coefficient": "2.3e-5 1/K"}
    d["materials"] = {"a": whole, "b": {k: v for k, v in scaled.items() if k in whole}}
    return d


def test_mc1_two_materials_are_joule_steady3d_bit_for_bit():
    ours, twin = solved(_two_layers(chain("extrude"))), solved(_two_layers(joule("extrude", 0.0025)))
    dc, heat = ours.results["dc"], ours.results["heat"]
    assert list(dc.mesh.region_names) == ["a", "b"] and len(set(np.asarray(dc.joule_power_density).round(3))) == 2
    assert _sha(dc.electric_potential) == _sha(twin.electric_potential)
    assert _sha(dc.joule_power_density) == _sha(twin.joule_power_density)
    assert _sha(heat.temperature) == _sha(twin.temperature)
    assert ours.summary()["couplings"]["joule_heat"]["conservation_residual"] == 0.0


# ----------------------------------------------------------------------------- MC2

@pytest.mark.parametrize("h", SIZES)
@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_mc2_the_heat_and_structure_members_agree_with_mechanics_thermoelastic3d(route, h):
    ours, twin = _chain(route, h), _thermoelastic(route, h)
    heat, structure = ours.results["heat"], ours.results["structure"]
    assert float(np.max(np.abs(np.asarray(heat.temperature) - np.asarray(twin.temperature)))) <= 1e-12
    assert _sha(structure.temperature) == _sha(heat.temperature)          # the structure holds what it was given
    largest = float(np.max(np.abs(twin.displacement)))
    assert float(np.max(np.abs(np.asarray(structure.displacement) - np.asarray(twin.displacement)))) <= 1e-12 * largest
    largest = float(np.max(np.abs(twin.stress)))
    assert float(np.max(np.abs(np.asarray(structure.stress) - np.asarray(twin.stress)))) <= 1e-9 * largest
    ours_force, twin_force = structure.reaction_force_by_support(), twin.reaction_force_by_support()
    assert list(ours_force) == list(twin_force)
    for key in ours_force:
        assert np.allclose(ours_force[key], twin_force[key], rtol=1e-9, atol=1e-9 * 1000.0)


def test_mc2_two_materials_agree_with_mechanics_thermoelastic3d():
    """The same heat as one source per region: the current density is the same in both layers, in series."""
    document = _two_layers(chain("extrude"))
    ours = solved(document)
    density = VOLTS / (0.012 / SIGMA + 0.008 / 4e4)                          # A/m^2
    twin = _two_layers(thermoelastic("extrude", 0.0025))
    twin["physics"]["solid"]["heat_source_density"] = {"a": f"{density ** 2 / SIGMA!r} W/m^3",
                                                       "b": f"{density ** 2 / 4e4!r} W/m^3"}
    twin = solved(twin)
    heat, structure = ours.results["heat"], ours.results["structure"]
    assert float(np.max(np.abs(np.asarray(heat.temperature) - np.asarray(twin.temperature)))) <= 1e-10
    largest = float(np.max(np.abs(twin.displacement)))
    assert float(np.max(np.abs(np.asarray(structure.displacement) - np.asarray(twin.displacement)))) <= 1e-10 * largest
    largest = float(np.max(np.abs(twin.stress)))
    assert float(np.max(np.abs(np.asarray(structure.stress) - np.asarray(twin.stress)))) <= 1e-9 * largest
    assert float(np.max(heat.temperature)) - T0 > 1.0                       # a heated bar, not a trivial agreement


ORTHOTROPIC = {"youngs_modulus": ["140 GPa", "10 GPa", "10 GPa"], "poisson_ratio": [0.3, 0.3, 0.45],
               "shear_modulus": ["5 GPa", "5 GPa", "3.4 GPa"],
               "linear_expansion_coefficient": ["0.5 ppm/K", "30 ppm/K", "30 ppm/K"]}


def _orthotropic(document):
    record = document["materials"]["bar"]
    for key in ("youngs_modulus", "poisson_ratio", "linear_expansion_coefficient"):
        del record[key]
    record["orthotropic"] = copy.deepcopy(ORTHOTROPIC)
    return document


@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_mc2_an_orthotropic_structure_agrees_with_mechanics_thermoelastic3d(route):
    """One record holds the elastic values by direction; the electric and heat members do not read it."""
    ours = solved(_orthotropic(chain(route, 0.0025)))
    twin = solved(_orthotropic(thermoelastic(route, 0.0025)))
    heat, structure = ours.results["heat"], ours.results["structure"]
    assert float(np.max(np.abs(np.asarray(heat.temperature) - np.asarray(twin.temperature)))) <= 1e-12
    largest = float(np.max(np.abs(twin.displacement)))
    assert float(np.max(np.abs(np.asarray(structure.displacement) - np.asarray(twin.displacement)))) <= 1e-12 * largest
    largest = float(np.max(np.abs(twin.stress)))
    assert float(np.max(np.abs(np.asarray(structure.stress) - np.asarray(twin.stress)))) <= 1e-9 * largest
    isotropic = _chain(route, 0.0025).results["structure"]
    assert float(np.max(np.abs(np.asarray(structure.displacement) - np.asarray(isotropic.displacement)))) > 0.1 * largest \
        or not np.allclose(structure.stress, isotropic.stress, rtol=1e-3)        # the record is read
    assert structure.summary()["materials"] == twin.summary()["materials"]


# ----------------------------------------------------------------------------- MC3

@pytest.mark.parametrize("h", SIZES)
@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_mc3_the_conduction_and_the_heat_balance_of_a_uniform_bar_are_exact(route, h):
    r = _chain(route, h)
    dc, heat = r.results["dc"], r.results["heat"]
    z = np.asarray(dc.mesh.nodes)[:, 2]
    assert float(np.max(np.abs(np.asarray(dc.electric_potential) - VOLTS * (1 - z / LENGTH)))) <= 1e-12 * VOLTS
    assert float(np.max(np.abs(np.asarray(dc.joule_power_density) - SOURCE))) <= 1e-10 * SOURCE
    current, power = SIGMA * AREA * VOLTS / LENGTH, SOURCE * AREA * LENGTH          # 25 A, 2.5 W
    assert dc.inward_current["z0"] == pytest.approx(current, rel=1e-9) == pytest.approx(25.0, rel=1e-12)
    assert float(dc.electric.joule_power) == pytest.approx(power, rel=1e-11) == pytest.approx(2.5, rel=1e-12)
    summary = heat.summary()
    assert summary["generated_heat_rate"]["value"] == pytest.approx(power, rel=1e-10)
    assert summary["outward_reaction_heat_rate"]["value"] == pytest.approx(power, rel=1e-10)


@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_mc3_the_reaction_of_a_bar_between_two_walls_converges_to_its_closed_form(route, record_property):
    """Both ends at 300 K, nu = 0: the mean rise is sigma V^2 / (12 k) and each wall pushes back E alpha A times it."""
    exact = E * ALPHA * AREA * SIGMA * VOLTS ** 2 / (12 * K)
    assert exact == pytest.approx(1000.0, rel=1e-12)
    errors = []
    for h in SIZES:
        force = _chain(route, h).results["structure"].reaction_force_by_support()
        assert force["z0"][2] == pytest.approx(-force["z1"][2], rel=1e-9) and force["z0"][2] > 0
        errors.append(abs(force["z0"][2] - exact))
    record_property("mc3_reaction_errors_newton", errors)
    print(f"MC3 reaction ({route}): errors {errors} N, order on the last pair {_order(errors)}")
    assert errors[0] > errors[1] > errors[2]
    assert _order(errors) >= 1.5


def test_mc3_the_shipped_example_gives_the_numbers_its_page_gives():
    """examples/simcase/multiphysics_joule_thermoelastic_bar3d.json: 0.1 V over 0.4 milliohm is 25 A and 2.5 W, exactly
    on any mesh; each wall pushes back 1000 N in the closed form and 997.7 N at the example's 1.25 mm."""
    from pathlib import Path
    path = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "multiphysics_joule_thermoelastic_bar3d.json"
    r = solved(json.loads(path.read_text(encoding="utf-8")))
    dc, structure = r.results["dc"], r.results["structure"]
    assert dc.inward_current["left"] == pytest.approx(25.0, rel=1e-9)
    assert float(dc.electric.joule_power) == pytest.approx(2.5, rel=1e-9)
    assert float(np.sum(r.results["heat"].solution.generated_heat_rate)) == pytest.approx(2.5, rel=1e-9)
    force = structure.reaction_force_by_support()
    assert force["left"][0] == pytest.approx(997.73, abs=0.005) and force["right"][0] == pytest.approx(-997.73, abs=0.005)
    assert not _warned(r.doc)


CONVECTING = {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
              "convection": {"z1": {"heat_transfer_coefficient": "500 W/(m^2 K)", "ambient_temperature": "300 K"}}}
ROLLERS = {key: "roller" for key in ("x0", "x1", "y0", "y1", "z0", "z1")}
NU = 0.3


def _rise(z):
    """theta(z) of the bar heated by SOURCE, held at 0 at z = 0 and convecting to 0 at z = L with h L / k = 1."""
    biot = 500.0 * LENGTH / K
    a = LENGTH * (1 + biot / 2) / (1 + biot)
    return SOURCE / K * (a * z - z ** 2 / 2), SOURCE / K * (a * z ** 2 / 2 - z ** 3 / 6), a


def test_mc3_one_end_convecting_and_six_rollers_converge(record_property):
    """Uniaxial strain along z: sigma_zz = -E alpha mean(theta) / (1 - 2 nu), everywhere; u_z from its integral."""
    _theta, whole, _a = _rise(LENGTH)
    mean = whole / LENGTH
    stress = -E * ALPHA * mean / (1 - 2 * NU)
    assert mean == pytest.approx(125.0 / 6.0, rel=1e-12) and stress == pytest.approx(-1.25e8, rel=1e-12)
    found = {"temperature": [], "displacement": [], "stress": [], "mean stress": [], "end reaction": []}
    for h in SIZES:
        r = solved(chain("extrude", h, nu=NU, supports=ROLLERS, heat=CONVECTING))
        heat, structure = r.results["heat"], r.results["structure"]
        z = np.asarray(heat.mesh.nodes)[:, 2]
        theta, integral, _ = _rise(z)
        found["temperature"].append(float(np.max(np.abs(np.asarray(heat.temperature) - T0 - theta))) / 28.125)
        exact = (1 + NU) / (1 - NU) * ALPHA * (integral - mean * z)
        found["displacement"].append(float(np.max(np.abs(np.asarray(structure.displacement)[:, 2] - exact)))
                                     / float(np.max(np.abs(exact))))
        szz = np.asarray(structure.stress)[:, 2, 2]
        found["stress"].append(float(np.max(np.abs(szz - stress))) / abs(stress))
        volume = heat.mesh.volumes()
        found["mean stress"].append(abs(float(volume @ szz) / float(volume.sum()) - stress) / abs(stress))
        force = structure.reaction_force_by_support()
        assert force["z0"][2] > 0 > force["z1"][2]                       # each wall pushes the bar back
        found["end reaction"].append(abs(force["z0"][2] + stress * AREA) / abs(stress * AREA))
    for name, errors in found.items():
        record_property(f"mc3_{name.replace(' ', '_')}_errors", errors)
        print(f"MC3 {name}: errors {errors}, order on the last pair {_order(errors)}")
        assert errors[0] > errors[1] > errors[2], name
    assert _order(found["temperature"]) >= 1.5
    assert _order(found["displacement"]) >= 1.5
    assert _order(found["stress"]) >= 0.9
    assert found["mean stress"][2] <= 1e-3


# ----------------------------------------------------------------------------- MC4

def test_mc4_the_chain_goes_through_the_shared_layer(monkeypatch):
    import galerkin.coupling
    real, carried = galerkin.coupling.transfer, []

    def counted(field, mesh, **named):
        carried.append((field.unit, field.location, len(field.values), type(mesh).__name__))
        return real(field, mesh, **named)
    monkeypatch.setattr(galerkin.coupling, "transfer", counted)
    r = solved(chain("extrude", 0.0025))
    mesh = r.results["heat"].mesh
    assert carried == [("W/m^3", "element", mesh.num_tets, "Mesh3D"), ("K", "node", mesh.num_nodes, "Mesh3D")]
    records = r.summary()["couplings"]
    assert list(records) == ["joule_heat", "expansion"]
    for name, unit, location in (("joule_heat", "W/m^3", "element"), ("expansion", "K", "node")):
        assert records[name]["mesh_signature"] == "match" and records[name]["transfer"] == "same_mesh"
        assert records[name]["unit"] == unit and records[name]["location"] == location
        assert records[name]["max_abs_difference"] == {"value": 0.0, "unit": unit}
    assert records["joule_heat"]["conservation_residual"] == 0.0           # the watts on tetrahedra, sent and received
    assert records["expansion"]["conservation_residual"] is None            # a temperature is no power
    assert r.summary()["solve_order"] == [["dc"], ["heat"], ["structure"]]


def test_mc4_the_watts_of_a_link_are_those_of_the_tetrahedra():
    """The integral behind ``conservation_residual``: element values by volume, node values by a quarter of it."""
    from galerkin.coupling import Field
    from simcase import multiphysics
    r = _chain("meshloom", 0.0025)
    mesh = r.results["heat"].mesh
    volume = mesh.volumes()
    density = np.asarray(r.results["dc"].joule_power_density, dtype=float)
    watts = multiphysics._integral(Field(mesh, density, location="element", unit="W/m^3"), mesh)
    assert watts == pytest.approx(float(volume @ density), rel=1e-14) == pytest.approx(2.5, rel=1e-9)
    weights = np.arange(1.0, mesh.num_nodes + 1.0)
    lumped = np.zeros(mesh.num_nodes)
    np.add.at(lumped, np.asarray(mesh.tets), np.repeat(volume / 4.0, 4).reshape(-1, 4))
    assert multiphysics._integral(Field(mesh, weights, location="node", unit="W/m^3"), mesh) == \
        pytest.approx(float(lumped @ weights), rel=1e-13)


# ----------------------------------------------------------------------------- MC5

def _no_mesh(monkeypatch):
    from simcase import thermal3d

    def refuse(*_args, **_named):
        raise AssertionError("a mesh was built before the refusal")
    monkeypatch.setattr(thermal3d, "build", refuse)


TABLE = {"model": "temperature_table", "temperature": {"unit": "K", "values": [300, 400]},
         "values": {"unit": "W/(m K)", "values": [10, 12]}}
MODEL = {"model": "linear_resistivity", "reference_conductivity": "1e5 S/m", "reference_temperature": "300 K",
         "resistivity_temperature_coefficient": "0.004 1/K", "valid": {"temperature": ["200 K", "600 K"]}}
NOT_COUPLED = '"{}" is not coupled in this release; run it as its own "0.3" document'
ON_THE_HEAT_ENTRY = "give heat inputs on the coupled thermal.steady3d entry"
ONE_CONSTANT = ('materials.bar.thermal_conductivity: a multiphysics document takes one constant thermal_conductivity, '
                'such as "2 W/(m K)"; a temperature table is read by a single-physics thermal.steady2d (region '
                'document) or thermal.steady3d document')


def _dc_heat(document, conductivity):
    """The chain without its structure member, which would refuse a table in its own words first."""
    del document["physics"]["structure"], document["couplings"]["expansion"]
    document["materials"]["bar"] = {"electrical_conductivity": f"{SIGMA!r} S/m", "thermal_conductivity": conductivity}


REFUSALS = [
    ("2d and 3d members", lambda d: d["physics"].update(heat={"type": "thermal.steady2d",
                                                              "prescribed_temperature": {"left": "300 K"}}),
     "E-CONTRACT", "physics",
     "a multiphysics document couples physics of one 3d component or physics of 2d regions, not both: dc, structure "
     "(electric.steady3d, mechanics.thermoelastic3d) take a 3d component and heat (thermal.steady2d) do not"),
    ("ten-node tetrahedra", lambda d: d["physics"]["structure"].update(element_order=2),
     "E-CONTRACT", "physics.structure.element_order",
     "a coupled temperature is carried on four-node tetrahedra; element_order 2 is not taken with it"),
    ("hexahedra", lambda d: d["mesh"].update(element_type="hexahedron"),
     "E-CONTRACT", "mesh.element_type", "a coupled temperature is carried on four-node tetrahedra"),
    ("a conductivity model", lambda d: d["materials"]["bar"].update(electrical_conductivity=MODEL),
     "E-CONTRACT", "materials.bar.electrical_conductivity", "a conductivity model needs an evaluation temperature"),
    ("a physmat conductivity table",
     lambda d: d["materials"]["bar"].update(electrical_conductivity="physmat:copper_vs_temperature"),
     "E-CONTRACT", "materials.bar.electrical_conductivity", "names a temperature table"),
    ("a thermal conductivity table", lambda d: d["materials"]["bar"].update(thermal_conductivity=TABLE),
     "E-CONTRACT", "materials.bar.thermal_conductivity", "a temperature table of thermal_conductivity is read by "),
    ("a thermal conductivity table, no structure", lambda d: _dc_heat(d, TABLE),
     "E-CONTRACT", "materials.bar.thermal_conductivity", ONE_CONSTANT),
    ("a physmat thermal conductivity table, no structure", lambda d: _dc_heat(d, "physmat:copper_vs_temperature"),
     "E-CONTRACT", "materials.bar.thermal_conductivity", ONE_CONSTANT),
    ("a physmat thermal conductivity table",
     lambda d: d["materials"]["bar"].update(thermal_conductivity="physmat:copper_vs_temperature"),
     "E-CONTRACT", "materials.bar.thermal_conductivity", "a temperature table of thermal_conductivity is read by "),
    ("the heat member's own source", lambda d: d["physics"]["heat"].update(heat_source_density="5 W/m^3"),
     "E-CONTRACT", "physics.heat.heat_source_density",
     "choose one heat source: the coupling into heat_source_density or an authored heat_source_density"),
    ("a fixed temperature on the structure",
     lambda d: d["physics"]["structure"].update(prescribed_temperature={"z0": "300 K"}),
     "E-CONTRACT", "physics.structure.prescribed_temperature", ON_THE_HEAT_ENTRY),
    ("a heat flux on the structure", lambda d: d["physics"]["structure"].update(inward_heat_flux={"z0": "5 W/m^2"}),
     "E-CONTRACT", "physics.structure.inward_heat_flux", ON_THE_HEAT_ENTRY),
    ("a convection on the structure", lambda d: d["physics"]["structure"].update(
        convection={"z0": {"heat_transfer_coefficient": "5 W/(m^2 K)", "ambient_temperature": "300 K"}}),
     "E-CONTRACT", "physics.structure.convection", ON_THE_HEAT_ENTRY),
    ("a heat source on the structure", lambda d: d["physics"]["structure"].update(heat_source_density="5 W/m^3"),
     "E-CONTRACT", "physics.structure.heat_source_density", ON_THE_HEAT_ENTRY),
    ("a region that does not conduct", lambda d: d["materials"]["bar"].pop("electrical_conductivity"),
     "E-PROPERTY-MISSING", "materials.bar.electrical_conductivity",
     "Electrical conductivity is missing for bar; electric.steady3d needs it"),
    ("a transient heat member", lambda d: d["physics"]["heat"].update(type="thermal.transient3d"),
     "E-CONTRACT", "physics.heat.type", "thermal.transient3d needs the times of a transient study"),
    ("a transient Joule member", lambda d: d["physics"]["dc"].update(type="joule.transient3d"),
     "E-CONTRACT", "physics.dc.type", NOT_COUPLED.format("joule.transient3d")),
    ("the bundled Joule type", lambda d: d["physics"]["dc"].update(type="joule.steady3d"),
     "E-CONTRACT", "physics.dc.type", NOT_COUPLED.format("joule.steady3d")),
    ("a 3d type with no coupling", lambda d: d["physics"]["structure"].update(type="mechanics.elasticity3d"),
     "E-CONTRACT", "physics.structure.type", NOT_COUPLED.format("mechanics.elasticity3d")),
    ("another transfer", lambda d: d["couplings"]["expansion"].update(transfer="nearest"),
     "E-CONTRACT", "couplings.expansion.transfer",
     '"nearest" is not a transfer this release reads; write "same_mesh" (the identity on one mesh)'),
    ("an output that is not coupled", lambda d: d["couplings"]["joule_heat"].update({"from": "dc.current_density"}),
     "E-CONTRACT", "couplings.joule_heat.from",
     "dc.current_density is an output joule3d saves but does not couple in this release; its coupled outputs: "
     "joule_power_density"),
    ("the structure's temperature as an output",
     lambda d: d["couplings"].update(back={"from": "structure.temperature", "to": "heat.heat_source_density",
                                           "transfer": "same_mesh"}),
     "E-CONTRACT", "couplings.back.from", "structure.temperature is an input port; from names an output port"),
    ("two links into one input",
     lambda d: d["couplings"].update(second={"from": "dc.joule_power_density", "to": "heat.heat_source_density",
                                             "transfer": "same_mesh"}),
     "E-CONTRACT", "couplings.second.to",
     'heat.heat_source_density takes one coupling (combine "single"); joule_heat already couples into it'),
]


@pytest.mark.parametrize("label,change,code,path,words", REFUSALS, ids=[r[0] for r in REFUSALS])
def test_mc5_refused_in_words_before_any_mesh(label, change, code, path, words, monkeypatch):
    _no_mesh(monkeypatch)
    document = chain("extrude", 0.005)
    change(document)
    found = _errors(_refused(document))
    assert any((c, p) == (code, path) and words in message for c, p, message in found), found


def test_mc5_the_run_of_the_plain_chain_builds_one_mesh_per_member(monkeypatch):
    """The control of ``_no_mesh``: the chain that is not refused does build, once for each member."""
    from simcase import thermal3d
    real, calls = thermal3d.build, []

    def counted(doc):
        calls.append(doc.sole_physics()[0])
        return real(doc)
    monkeypatch.setattr(thermal3d, "build", counted)
    solved(chain("extrude", 0.005))
    assert calls == ["dc", "heat", "structure"]


def test_mc5_different_regions_on_the_same_tetrahedra_are_refused(monkeypatch):
    """What ``same_mesh`` checks beyond nodes and tetrahedra: a member whose mesh names its regions otherwise."""
    from simcase import thermal3d
    real = thermal3d.prepare_coupled

    def renamed(view):
        state = real(view)
        if view.sole_physics()[0] == "heat":
            state.element_regions = np.array(["other"] * len(state.element_regions), dtype=object)
        return state
    monkeypatch.setattr(thermal3d, "prepare_coupled", renamed)
    exc = _refused(chain("extrude", 0.005))
    assert "couplings.joule_heat: same_mesh needs one mesh, but dc and heat assign different regions to the same " \
           "tetrahedra" in str(exc)


def test_mc5_different_meshes_are_refused(monkeypatch):
    """A member that builds another mesh than its sender: the transfer refuses, in the words of tetrahedra."""
    from simcase import thermal3d
    real = thermal3d.build

    def coarser(doc):
        if doc.sole_physics()[0] == "heat":
            other = Document.from_dict(chain("extrude", 0.01))
            return real(other.views["heat"])
        return real(doc)
    monkeypatch.setattr(thermal3d, "build", coarser)
    exc = _refused(chain("extrude", 0.005))
    assert "couplings.joule_heat: same_mesh needs one mesh, but dc and heat built different meshes (nodes or " \
           "tetrahedra differ)" in str(exc)


def test_mc5_the_words_of_the_2d_chain_are_as_they_were():
    """``same_mesh`` on triangles: the two refusals name triangles, as before the 3D chain."""
    from pathlib import Path
    from types import SimpleNamespace

    from galerkin.coupling import Field
    from simcase import multiphysics
    from simcase.registry import kind_of_type
    path = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "multiphysics_joule_thermoelastic_strip.json"
    tree = json.loads(path.read_text(encoding="utf-8"))
    hook = kind_of_type("thermal.steady2d").coupling
    state = hook.prepare(Document.from_dict(copy.deepcopy(tree)), "heat")
    tree["mesh"]["element_size"] = "0.2 mm"
    coarser = hook.prepare(Document.from_dict(tree), "heat")
    assert not hasattr(state.mesh, "tets") and len(coarser.mesh.triangles) < len(state.mesh.triangles)
    edge = multiphysics._Edge("joule_heat", "dc", "joule_power_density", "heat", "heat_source_density",
                              "joule_power_density", "W/m^3")
    sent = Field(state.mesh, np.ones(len(state.mesh.triangles)), location="element", unit="W/m^3")
    received, record = multiphysics._transfer(edge, sent, state)
    assert record["mesh_signature"] == "match" and record["conservation_residual"] == 0.0
    with pytest.raises(DocumentError) as err:
        multiphysics._transfer(edge, sent, coarser)
    assert str(err.value).startswith("couplings.joule_heat: same_mesh needs one mesh, but dc and heat built different "
                                     "meshes (nodes or triangles differ)")
    other = SimpleNamespace(mesh=state.mesh, triangle_regions=np.array(["other"] * len(state.mesh.triangles), dtype=object))
    with pytest.raises(DocumentError) as err:
        multiphysics._transfer(edge, sent, other)
    assert str(err.value).startswith("couplings.joule_heat: same_mesh needs one mesh, but dc and heat assign different "
                                     "regions to the same triangles")


# ----------------------------------------------------------------------------- MC6

def _warned(doc):
    return {d.code for d in doc.diagnostics if d.code.startswith("W-")}


@pytest.mark.parametrize("route,h,nu", [("extrude", 0.01, 0.0), ("extrude", 0.005, 0.49), ("meshloom", 0.01, 0.0),
                                        ("meshloom", 0.005, 0.49)])
def test_mc6_the_chain_warns_where_the_bundled_kinds_warn(route, h, nu):
    ours = solved(chain(route, h, nu=nu))
    bundled = _warned(solved(joule(route, h)).doc) | _warned(solved(thermoelastic(route, h, nu=nu)).doc)
    assert bundled == {"W-SOURCE-RESOLUTION", "W-P1-LOCKING"}            # a coarse bar: both kinds warn
    assert _warned(ours.doc) == bundled
    where = {(d.code, d.path) for d in ours.doc.diagnostics if d.code.startswith("W-")}
    assert where == {("W-SOURCE-RESOLUTION", "physics.heat.heat_source_density"), ("W-P1-LOCKING", "mesh.element_size")}
    (note,) = [d for d in ours.doc.diagnostics if d.code == "W-SOURCE-RESOLUTION"]
    assert str(note.message).startswith("the coupled heat source in region 'bar' bends the temperature by ")


def test_mc6_the_warning_of_stiff_tetrahedra_names_no_key_the_coupled_structure_refuses():
    """``mechanics.thermoelastic3d`` of its own advises element_order 2; with a coupled temperature that key is refused."""
    (ours,) = [str(d.message) for d in solved(chain("extrude", 0.005, nu=0.49)).doc.diagnostics if d.code == "W-P1-LOCKING"]
    (own,) = [str(d.message) for d in solved(thermoelastic("extrude", 0.005, nu=0.49)).doc.diagnostics
              if d.code == "W-P1-LOCKING"]
    assert "Use element_order 2, or a smaller element size" in own
    assert "element_order" not in ours and "Use a smaller element size, at least 8 cells through a wall that bends" in ours
    assert ours == own.replace("Use element_order 2, or a smaller element size", "Use a smaller element size")


RADIATING = {"emissivity": 1.0, "ambient_temperature": "1400 K"}


def _source_notes(document):
    return [str(d.message) for d in solved(document).doc.diagnostics if d.code == "W-SOURCE-RESOLUTION"]


def test_mc6_the_check_of_a_coupled_source_leaves_out_the_faces_it_does_not_know():
    """Heat that leaves by radiation is not heat the mesh lost: with both ends radiating, the bend of an edge along the
    bar is q dz^2 / (8 k), under 1 % of the span, and nothing is told. The check is still made beside such a face."""
    document = chain("extrude", 0.0034, heat={"type": "thermal.steady3d", "radiation": {"z0": RADIATING, "z1": RADIATING}})
    document["physics"]["dc"]["prescribed_electric_potential"]["z0"] = "0.3 V"
    document["physics"]["structure"]["supports"] = {"z0": "fixed"}
    r = solved(document)
    heat = r.results["heat"]
    span = 1400.0 - float(np.min(heat.temperature))
    bend = SIGMA * (0.3 / LENGTH) ** 2 * (LENGTH / 6) ** 2 / (8 * K)           # six layers of elements along the bar
    assert abs(span) > 200 and bend < 0.015 * abs(span)
    assert not [d for d in r.doc.diagnostics if d.code == "W-SOURCE-RESOLUTION"]
    side = chain("extrude", 0.01, heat={**HEAT, "radiation": {"right": {"emissivity": 1e-6, "ambient_temperature": "300 K"}}})
    (note,) = _source_notes(side)                       # the edges on the side that radiates are left out, the others are not
    assert note.startswith("the coupled heat source in region 'bar' bends the temperature by ")


def test_mc6_the_check_of_a_coupled_source_is_not_made_with_a_conductivity_by_direction():
    """The check knows one conductivity for each tetrahedron. Along the bar the heat sees 100 W/(m K) in both documents
    and the temperatures are equal; the smallest value, 1 W/(m K), would tell of a bend the size of the whole span."""
    coarse = chain("extrude", 0.0025)
    coarse["materials"]["bar"]["thermal_conductivity"] = "100 W/(m K)"
    by_direction = copy.deepcopy(coarse)
    by_direction["materials"]["bar"]["thermal_conductivity"] = ["1 W/(m K)", "1 W/(m K)", "100 W/(m K)"]
    one, three = solved(coarse), solved(by_direction)
    assert float(np.max(np.abs(np.asarray(one.results["heat"].temperature)
                               - np.asarray(three.results["heat"].temperature)))) <= 1e-10
    assert [d.code for d in one.doc.diagnostics if d.code == "W-SOURCE-RESOLUTION"] == ["W-SOURCE-RESOLUTION"]
    assert not [d for d in three.doc.diagnostics if d.code == "W-SOURCE-RESOLUTION"]


def test_mc6_a_chain_solved_finely_carries_no_warning_of_its_own():
    ours = _chain("extrude", SIZES[-1])
    bundled = _warned(_joule("extrude", SIZES[-1]).doc) | _warned(_thermoelastic("extrude", SIZES[-1]).doc)
    assert _warned(ours.doc) <= bundled and not _warned(ours.doc)


def test_mc6_the_notes_of_each_member_reach_the_document():
    ours = _chain("extrude", 0.0025)
    paths = {d.path for d in ours.doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY"}
    assert {"physics.dc.prescribed_electric_potential.left", "physics.heat.prescribed_temperature.left",
            "physics.structure.supports.right"} <= paths
    assert not any(".structure.inward_heat_flux" in (p or "") for p in paths)      # no heat is solved there


# ----------------------------------------------------------------------------- MC7

def test_mc7_the_mesh_limit_refuses_a_member_as_it_refuses_the_members_own_document():
    limited = chain("extrude", 0.005)
    limited["mesh"]["element_count_limit"] = 10
    alone = joule("extrude", 0.005)                                         # the electric member, as its own document
    alone["materials"]["bar"].pop("thermal_conductivity")
    alone["physics"] = {"dc": copy.deepcopy(ELECTRIC)}
    alone["mesh"]["element_count_limit"] = 10
    ours, single = _errors(_refused(limited)), _errors(_refused(alone))
    assert [(c, p) for c, p, _m in ours] == [(c, p) for c, p, _m in single] == [("E-MESH-ESTIMATE",
                                                                                 "mesh.element_count_limit")]
    assert ours[0][2] == single[0][2] and "the limit is 10" in ours[0][2]


def test_mc7_the_saved_result(tmp_path):
    r = _chain("extrude", 0.0025)
    out = r.save(tmp_path / "out")
    assert sorted(p.name for p in out.iterdir()) == ["dc", "heat", "log.txt", "model.json", "structure",
                                                     "summary.json"]
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["result"] == "multiphysics-run-v1" and summary["format"] == ENVELOPE
    assert summary["physics"] == {
        "dc": {"type": "electric.steady3d", "result": "electric.steady3d-result-v1", "folder": "dc"},
        "heat": {"type": "thermal.steady3d", "result": "thermal.steady3d-result-v2", "folder": "heat"},
        "structure": {"type": "mechanics.thermoelastic3d", "result": "mechanics.thermoelastic3d-coupled-result-v1",
                      "folder": "structure"}}
    for member in ("dc", "heat", "structure"):
        assert sorted(p.name for p in (out / member).iterdir()) == ["fields.npz", "log.txt", "summary.json"]
    member = json.loads((out / "structure" / "summary.json").read_text(encoding="utf-8"))
    assert member["result_format"] == "mechanics.thermoelastic3d-coupled-result-v1"
    assert member["field_layout"] == "thermoelastic3d-coupled-p1-node-tet-regions-v1"
    assert not {"generated_heat_rate", "heat_rate_imbalance", "prescribed_temperature", "convection",
                "reaction_heat_rate_by_boundary"} & set(member)
    with np.load(out / "structure" / "fields.npz", allow_pickle=False) as f:
        assert tuple(f.files)[:13] == ("node_coordinates", "tetrahedra", "tetrahedron_regions", "temperature",
                                       "displacement", "strain", "stress", "von_mises_stress", "applied_force",
                                       "reaction_force", "residual_force", "prescribed_node_ids",
                                       "prescribed_components")
        assert "heat_flux" not in f.files and _sha(f["temperature"]) == _sha(r.results["heat"].temperature)
    log = (out / "log.txt").read_text(encoding="utf-8")
    assert "solve order: dc -> heat -> structure" in log and "physics heat (thermal.steady3d): inputs " \
        "heat_source_density" in log and "heat_source_density from a coupling" in log
    assert "thermal stress at a coupled temperature, on a 3d component" in log
    from simcase.registry import kind_of_type
    assert isinstance(r.results["structure"], kind_of_type("mechanics.thermoelastic3d").result_types)


def test_mc7_a_run_leaves_the_views_of_the_document_as_they_were():
    """Each member is solved on a copy of its view, as ``simcase.run`` solves a copy of a document: a second run of
    the same document gives the same notes, not the first run's twice."""
    document = Document.from_dict(chain("extrude", 0.01))
    before = {name: [(d.code, d.path) for d in view.diagnostics] for name, view in document.views.items()}
    first = run(document, verbose=False)
    assert {name: [(d.code, d.path) for d in view.diagnostics] for name, view in document.views.items()} == before
    second = run(document, verbose=False)
    for name in ("dc", "heat", "structure"):
        notes = [(d.code, d.path) for d in second.results[name].doc.diagnostics]
        assert notes == [(d.code, d.path) for d in first.results[name].doc.diagnostics]
        assert len(notes) == len(set(notes))
    assert ("W-SOURCE-RESOLUTION", "physics.heat.heat_source_density") in [
        (d.code, d.path) for d in second.results["heat"].doc.diagnostics]


def test_mc7_the_structure_refuses_a_temperature_it_cannot_take():
    """The hook of the structure kind, called as the runner calls it, with a temperature no heat solve here gives.
    (A field of a coupling holds finite numbers only, so a temperature that is not finite cannot arrive.)"""
    value = -5.0
    words = "physics.structure: the coupled temperature falls to -5 K, below 0 K; check the physics that gives it"
    from galerkin.coupling import Field
    from simcase.registry import kind_of_type
    document = Document.from_dict(chain("extrude", 0.01))
    hook = kind_of_type("mechanics.thermoelastic3d").coupling
    state = hook.prepare(document, "structure")
    values = np.full(state.mesh.num_nodes, 300.0)
    values[3] = value
    with pytest.raises(DocumentError) as err:
        hook.solve(state, {"temperature": Field(state.mesh, values, location="node", unit="K")}, False)
    assert (err.value.code, err.value.path) == ("E-DOMAIN", "physics.structure") and words in str(err.value)
    with pytest.raises(DocumentError) as err:
        hook.solve(state, {}, False)
    assert "physics.structure: the coupled temperature input is required" in str(err.value)


def test_mc7_the_structure_summary_records_element_order_1():
    document = chain("extrude", 0.005)
    document["physics"]["structure"]["element_order"] = 1
    assert solved(document).results["structure"].summary()["element_order"] == 1
    assert "element_order" not in solved(chain("extrude", 0.005)).results["structure"].summary()


def test_mc7_a_structure_member_without_a_link_solves_its_own_heat():
    """The hook of the structure kind with no temperature coming in: the kind's usual solve and result."""
    document = chain("extrude", 0.0025)
    del document["couplings"]["expansion"]
    document["physics"]["structure"].update(prescribed_temperature={"z0": "300 K", "z1": "300 K"},
                                            heat_source_density=f"{SOURCE!r} W/m^3")
    r = solved(document)
    twin = _thermoelastic("extrude", 0.0025)
    assert r.results["structure"].result_format == twin.result_format == "mechanics.thermoelastic3d-result-v3"
    assert _sha(r.results["structure"].displacement) == _sha(twin.displacement)
