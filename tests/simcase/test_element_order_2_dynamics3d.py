# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""element_order 2 of the dynamic 3D structural documents (registered 2026-12-23 before the code).

- O1: element_order 1 is the document without the key, bit for bit.
- O2: at order 2 the run is the engine called directly and the solve on the read-back mesh, bit for bit.
- V1: with a fluid of 1e-6 kg/m^3 the plate of a vibro-acoustic document moves as in the harmonic document, 1e-4.
- V2, E1: the examples at their own load change by at most 5 % at half the element size, and their first structural
  frequency is at most 5 % too stiff.
- S1, V3: the size bounds of order 2 refuse before the solve.
"""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import galerkin.random_vibration3d
import galerkin.response_spectrum3d
import galerkin.structural_harmonic3d
import galerkin.structural_transient3d
import galerkin.vibroacoustics3d
import numpy as np
import pytest
from galerkin import QuadraticMesh3D
from galerkin.mesh3d import Mesh3D
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d

import simcase
from simcase import (Document, DocumentError, build_thermal3d_mesh, mesh3d_from_arrays,
                     mesh3d_to_arrays, run)

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def shipped(name, size=None, **keys):
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    if size is not None:
        data["mesh"]["element_size"] = size
    (entry,) = data["physics"].values()
    entry.update(keys)
    return data


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def sha(arrays):
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in arrays.items()}


HARMONIC, VIBRO, TRANSIENT = "harmonic_plate", "vibroacoustic_plate_cavity", "transient_plate"
SPECTRUM, RANDOM = "response_spectrum_cantilever", "random_vibration_cantilever"
ALL = (HARMONIC, VIBRO, TRANSIENT, SPECTRUM, RANDOM)
COARSE = {HARMONIC: "10 mm", VIBRO: "20 mm", TRANSIENT: "10 mm", SPECTRUM: "50 mm", RANDOM: "12 mm"}


@pytest.mark.parametrize("name", ALL)
def test_o1_order_1_is_the_document_without_the_key(name):
    given = shipped(name, COARSE[name], element_order=1)
    absent = copy.deepcopy(given)
    (entry,) = absent["physics"].values()
    del entry["element_order"]
    a, b = solved(given), solved(absent)
    assert sha(a.arrays()) == sha(b.arrays()) and "-p1-" in a.field_layout and a.field_layout == b.field_layout
    assert a.summary()["element_order"] == 1 and "element_order" not in b.summary()


def solver_mesh(data):
    built = build_thermal3d_mesh(data)
    return built, getattr(built, "mesh", built)


def direct(name, data):
    """The engine called with arguments built here from the mesh alone."""
    mesh = solver_mesh(data)[1]
    quadratic = QuadraticMesh3D(mesh)
    if name in (TRANSIENT, SPECTRUM, RANDOM):
        (entry,) = data["physics"].values()
        young, poisson, density = (200e9, 0.3, 7800.0) if name == SPECTRUM else (70e9, 0.33, 2700.0)
        held = np.flatnonzero(np.abs(quadratic.nodes[:, 0]) < 1e-12)
        common = dict(youngs_modulus={r: young for r in mesh.region_names}, poisson_ratio={r: poisson for r in mesh.region_names},
                      mass_density={r: density for r in mesh.region_names},
                      prescribed_displacement={(int(n), c): 0.0 for n in held for c in range(3)})
        if name == TRANSIENT:
            return mesh, galerkin.structural_transient3d.solve_structural_transient_3d(
                quadratic, **common, time=[float(f"{v}e-6") for v in data["study"]["time"]["values"]],
                traction={"z1": [0.0, 0.0, -1000.0]})
        common.update(excitation_direction=entry["excitation_direction"], mode_count=entry["mode_count"])
        if name == SPECTRUM:
            spec = entry["design_spectrum"]
            return mesh, galerkin.response_spectrum3d.solve_response_spectrum_3d(
                quadratic, **common, combination="cqc", zero_period_acceleration=3.0, rigid_response="lindley_yow",
                spectrum=galerkin.response_spectrum3d.DesignSpectrum(
                    modal_damping_ratio=0.05, period=spec["period"]["values"],
                    spectral_acceleration=spec["spectral_acceleration"]["values"]))
        tip = int(np.argmin(np.linalg.norm(quadratic.nodes - [0.12, 0, 0], axis=1)))
        return mesh, galerkin.random_vibration3d.solve_random_vibration_3d(
            quadratic, **common, frequency=entry["frequency"]["values"], modal_damping_ratio=0.02, response_nodes=[tip],
            base_acceleration_spectral_density=entry["base_acceleration_spectral_density"]["values"])
    if name == HARMONIC:
        held = np.unique(quadratic.tagged_faces["left"])
        regions = mesh.region_names
        return mesh, galerkin.structural_harmonic3d.solve_structural_harmonic_3d(
            quadratic, youngs_modulus={r: 70e9 for r in regions}, poisson_ratio={r: 0.33 for r in regions},
            mass_density={r: 2700.0 for r in regions},
            prescribed_displacement={(int(n), c): 0.0 for n in held for c in range(3)},
            frequency=np.array([100.0, 500.0, 1000.0]), traction={"z1": [0.0, 0.0, -1000.0]},
            stiffness_proportional_damping_coefficient=1e-5)
    nodes, solid = quadratic.nodes, np.zeros(quadratic.num_nodes, dtype=bool)
    solid[np.unique(quadratic.tets[mesh.regions == list(mesh.region_names).index("aluminium")])] = True
    side = (np.abs(nodes[:, :2] - 0.05) > 0.05 - 1e-9).any(axis=1)
    return mesh, galerkin.vibroacoustics3d.solve_vibroacoustic_3d(
        quadratic, frequency=np.array([200.0, 800.0]), solid_region_names=["aluminium"],
        mass_density={"aluminium": 2700.0, "water": 1000.0}, youngs_modulus={"aluminium": 70e9},
        poisson_ratio={"aluminium": 0.33}, speed_of_sound={"water": 1500.0}, traction={"z1": [0.0, 0.0, -1000.0]},
        prescribed_displacement={(int(n), c): 0.0 for n in np.flatnonzero(side & solid) for c in range(3)},
        stiffness_proportional_damping_coefficient=1e-5)


#: the kind's name in simcase.solve_* and simcase.check_*, and the engine's arrays compared
KINDS = {HARMONIC: ("harmonic3d", {k: k for k in ("frequency", "displacement", "stress", "reaction_force", "relative_residual")}),
         VIBRO: ("vibroacoustic3d", {k: k for k in ("frequency", "displacement", "acoustic_pressure", "relative_residual")}),
         TRANSIENT: ("transient3d", {k: k for k in ("displacement", "velocity", "acceleration", "applied_force", "stress",
                                                    "reaction_force", "strain_energy", "external_work")}),
         SPECTRUM: ("response_spectrum3d", {"frequency": "natural_frequency", **{k: k for k in (
             "displacement", "stress", "reaction_force", "base_shear", "effective_mass")}}),
         RANDOM: ("random_vibration3d", {"modal_frequency": "natural_frequency", **{k: k for k in (
             "rms_displacement", "rms_acceleration", "rms_stress", "displacement_spectral_density")}})}


@pytest.mark.parametrize("name", ALL)
def test_o2_the_run_is_the_direct_solve_and_the_solve_on_the_read_back(name, tmp_path):
    data, (kind, compared) = shipped(name, COARSE[name]), KINDS[name]
    assert set(ALL) == set(KINDS)
    result = solved(data)
    mesh, engine = direct(name, data)
    arrays = result.arrays()
    for key, theirs in compared.items():
        assert np.array_equal(arrays[key].reshape(getattr(engine, theirs).shape), getattr(engine, theirs)), key
    back = mesh3d_from_arrays(mesh3d_to_arrays(solver_mesh(data)[0], data), data)
    getattr(simcase, f"check_{kind}")(Document.from_dict(copy.deepcopy(data)), back)
    again = getattr(simcase, f"solve_{kind}")(Document.from_dict(copy.deepcopy(data)), back, verbose=False)
    assert sha(again.arrays()) == sha(arrays)
    quadratic = QuadraticMesh3D(mesh)
    assert arrays["tetrahedra"].shape == (mesh.num_tets, 10)
    assert np.array_equal(arrays["node_coordinates"], quadratic.nodes)
    assert set(arrays["prescribed_node_ids"].tolist()) - set(range(mesh.num_nodes))          # mid-edge nodes are held
    summary = result.summary()
    assert summary["element_order"] == 2 and summary["mesh"]["quadratic_nodes"] == quadratic.num_nodes
    assert "-p2-" in summary["field_layout"] and "element_order 2" in Document.from_dict(data).summary()
    out = result.save(tmp_path / "saved")
    with np.load(out / "fields.npz") as saved:
        assert sha({k: saved[k] for k in arrays}) == sha(arrays)


def test_v1_in_a_vanishing_fluid_the_plate_moves_as_in_the_harmonic_document():
    vibro = shipped(VIBRO, "20 mm")
    vibro["materials"]["water"]["mass_density"] = "1e-6 kg/m^3"
    alone = copy.deepcopy(vibro)
    (component,) = alone["geometry"]["components"].values()
    (entry,) = alone["physics"].values()
    entry["type"] = "mechanics.harmonic3d"
    component["domain"]["zmax"] = 2
    component["features"][0]["layers"] = [{"name": "plate", "thickness": 2, "material": "aluminium"}]
    del alone["materials"]["water"]
    coupled, dry = solved(vibro), solved(alone)
    for j in range(2):
        a, b = coupled.maximum_displacement_amplitude[j], dry.maximum_displacement_amplitude[j]
        print(f"V1 {coupled.frequency[j]:g} Hz: {a:.8g} against {b:.8g} m, {a / b - 1:.2e}")
        assert abs(a / b - 1) <= 1e-4


def first_frequency(data, solid_region):
    """Hz: the first mode of the example's solid alone on its own mesh, ten-node tetrahedra."""
    mesh = build_thermal3d_mesh(data)
    tets = mesh.tets[np.asarray(mesh.regions) == list(mesh.region_names).index(solid_region)]
    nodes, inverse = np.unique(tets, return_inverse=True)
    solid = QuadraticMesh3D(Mesh3D(mesh.nodes[nodes], inverse.reshape(tets.shape)))
    x = solid.nodes
    held = np.abs(x[:, 0]) < 1e-9
    if solid_region == "aluminium" and len(mesh.region_names) > 1:
        held = (np.abs(x[:, :2] - 0.05) > 0.05 - 1e-9).any(axis=1)
    return float(solve_prestressed_modes_3d(
        solid, youngs_modulus=70e9, poisson_ratio=0.33, mass_density=2700.0,
        prescribed_displacement={(int(n), c): 0.0 for n in np.flatnonzero(held) for c in range(3)}).frequency[0])


@pytest.mark.parametrize("name, sizes", [
    (HARMONIC, ("5 mm", "2.5 mm")),
    pytest.param(TRANSIENT, ("5 mm", "2.5 mm"), marks=pytest.mark.slow),
    pytest.param(VIBRO, ("10 mm", "5 mm"), marks=pytest.mark.slow)])
def test_e1_the_example_is_converged_within_5_percent(name, sizes):
    data = shipped(name)
    assert data["mesh"]["element_size"] == sizes[0] and "coarse" not in data["name"]
    region = build_thermal3d_mesh(data).region_names[-1]
    frequency = [first_frequency(shipped(name, size), region) for size in sizes]
    too_stiff = 1 - (frequency[1] / frequency[0]) ** 2
    print(f"E1 {name}: first frequency {frequency[0]:.2f} Hz, {frequency[1]:.2f} at half the size, {too_stiff:.2%}")
    assert 0 <= too_stiff <= 0.05
    if name == VIBRO:
        return          # half the size is above the bound; run once by hand (V2, on the page)
    a, b = solved(data), solved(shipped(name, sizes[1]))
    peak = [r.maximum_displacement_magnitude.max() if name == TRANSIENT else r.maximum_displacement_amplitude for r in (a, b)]
    change = np.atleast_1d(peak[0] / peak[1] - 1)
    print(f"E1 {name}: max |u| {peak[0]}, change {change}")
    assert np.abs(change).max() <= 0.05


@pytest.mark.parametrize("name, size, count", [
    (TRANSIENT, "1.9 mm", r"ten-node dofs × 3 = [\d,]+ displacement unknowns at element_order 2; the limit is 76,000"),
    (SPECTRUM, "12.5 mm", "= 90,522 displacement unknowns at element_order 2; the limit is 76,000"),
    (RANDOM, "2 mm", "= 97,893 displacement unknowns at element_order 2; the limit is 76,000"),
    (HARMONIC, "1.9 mm", r"ten-node dofs × 3 = [\d,]+ displacement unknowns at element_order 2; the limit is 76,000"),
    (VIBRO, "5 mm", r"ten-node dofs × 3 \+ [\d,]+ fluid ten-node dofs = 126,750 coupled unknowns; the limit is 76,000")])
def test_s1_a_mesh_above_the_bound_is_refused_before_the_solve(name, size, count, monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    for module, solve in (("structural_harmonic3d", "solve_structural_harmonic_3d"), ("vibroacoustics3d", "solve_vibroacoustic_3d"),
                          ("structural_transient3d", "solve_structural_transient_3d"),
                          ("response_spectrum3d", "solve_response_spectrum_3d"),
                          ("random_vibration3d", "solve_random_vibration_3d")):
        monkeypatch.setattr(getattr(galerkin, module), solve, boom)
    with pytest.raises(DocumentError, match=count) as err:
        solved(shipped(name, size))
    assert err.value.path == "mesh.element_size" and err.value.code == "E-MESH-COUNT"
    assert "element_order 1" in str(err.value)


@pytest.mark.parametrize("name", ALL)
@pytest.mark.parametrize("order", [0, 3, "2"])
def test_another_order_is_refused(name, order):
    (physics,) = shipped(name)["physics"]
    with pytest.raises(DocumentError) as err:
        Document.from_dict(shipped(name, element_order=order))
    assert err.value.path == f"physics.{physics}.element_order"
