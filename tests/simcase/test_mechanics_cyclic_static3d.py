# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.cyclic_elasticity3d against its criteria registered on 2026-12-24 (K1, K7, K8, K9, K11). Inputs of the comparisons are written here in SI
units, and supports are picked by the coordinates of the nodes."""
import copy
import json
import math

import cyclic_documents as D
import numpy as np
import pytest

from galerkin.cyclic_symmetry3d import WheelLoad3D, solve_cyclic_elasticity_3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from simcase import Document, DocumentError, build_cyclic_sector, run, solve_cyclic_elasticity3d
from simcase.examples import EXAMPLES

STEEL = dict(youngs_modulus=D.YOUNG, poisson_ratio=D.POISSON)
RPM = math.pi / 30


def solved(document):
    return run(Document.from_dict(copy.deepcopy(document)), verbose=False)


def held(mesh, radius, sides, at=(0.0, 0.0)):
    """All components on the polygon of ``sides`` in the circle of ``radius`` (m) about an axis along z through ``at``."""
    r = np.hypot(mesh.nodes[:, 0] - at[0], mesh.nodes[:, 1] - at[1])
    on = (r >= radius * math.cos(math.pi / sides) * (1 - 1e-7)) & (r <= radius * (1 + 1e-7))
    return {(int(n), c): 0.0 for n in np.flatnonzero(on) for c in range(3)}


def one_of(count, sector, vector):
    out = np.zeros((count, 3))
    out[sector] = vector
    return out


#: name -> (document, order, N, sides of the bore, the engine's loads)
DIRECT = {
    "example": (EXAMPLES["cyclic_fan_blade_force"], 2, 9, 18, dict(
        angular_velocity=6000 * RPM, mass_density=D.DENSITY, wheel_load=WheelLoad3D(traction={"face": one_of(9, 0, [-68e3, 188e3, 0])}))),
    "weight": (D.loaded_wheel(7, at=(12.0, -30.0), size="25 mm", order=1, chords=4, wheel_body_force_density={"all": ["0 N/m^3", "-77 kN/m^3", "0 N/m^3"]}), 1, 7, 28, dict(
        wheel_load=WheelLoad3D(body_force_density=np.tile([0.0, -77e3, 0.0], (7, 1))))),
    "mixed": (D.loaded_wheel(5, size="30 mm", chords=4, traction={"rim": ["2 MPa", "1 MPa", "0 MPa"]}, gauge_pressure={"z1": "3 MPa"},
                             body_force_density=["0 N/m^3", "0 N/m^3", "-77 kN/m^3"],
                             wheel_traction={"z0": {"1": ["0 MPa", "0 MPa", "2 MPa"], "4": ["1 MPa", "0 MPa", "0 MPa"]}}), 2, 5, 20, dict(
        traction={"rim": [2e6, 1e6, 0.0], "z1": [0.0, 0.0, -3e6]}, body_force_density=[0.0, 0.0, -77e3],
        wheel_load=WheelLoad3D(traction={"z0": one_of(5, 1, [0, 0, 2e6]) + one_of(5, 4, [1e6, 0, 0])}))),
}


@pytest.mark.parametrize("name", DIRECT)
def test_k1_the_arrays_of_the_direct_engine_call(name):
    document, order, count, sides, loads = DIRECT[name]
    sector = build_cyclic_sector(document)
    mesh = QuadraticMesh3D(sector) if order == 2 else sector
    at = (0.012, -0.03) if name == "weight" else (0.0, 0.0)
    direct = solve_cyclic_elasticity_3d(mesh, cut_faces=("cut_low", "cut_high"), sector_count=count, rotation_axis=(0, 0, 1), position=(*at, 0),
                                        prescribed_displacement=held(mesh, 0.02, sides, at), **STEEL, **loads)
    result = solved(document)
    for key in ("displacement", "stress", "applied_force", "reaction_force", "harmonic_index"):
        assert np.array_equal(getattr(result, key), getattr(direct, key)), key
    given = solve_cyclic_elasticity3d(document, sector, verbose=False)
    assert np.array_equal(given.displacement, result.displacement)


def test_k7_a_ring_under_its_own_spin():
    """Plane strain between rollers, held at the bore: u = A r + B / r - (1 - n^2) rho w^2 r^3 / (8 E), with E and n of plane strain."""
    inner, outer, speed = 0.06, 0.1, 2000.0
    young, ratio = D.YOUNG / (1 - D.POISSON ** 2), D.POISSON / (1 - D.POISSON)
    load = (1 - ratio ** 2) * D.DENSITY * speed ** 2 / (8 * young)
    rows = [[inner, 1 / inner], [1 + ratio, -(1 - ratio) / outer ** 2]]
    a, b = np.linalg.solve(rows, [load * inner ** 3, load * (3 + ratio) * outer ** 2])
    exact = a * outer + b / outer - load * outer ** 3
    errors = []
    for chords, size in ((2, "20 mm"), (4, "10 mm")):
        fit = 1 / math.sqrt(math.sin(2 * math.pi / 24 / chords) / (2 * math.pi / 24 / chords))      # polygons of the circle's area
        result = solved(D.loaded_wheel(24, outer=100 * fit, inner=60 * fit, blade=False, layers=((5.0, True, True),), chords=chords, size=size,
                                       supports={"bore": "fixed", "z0": "roller", "z1": "roller"}, angular_velocity=f"{speed} rad/s"))
        r = np.hypot(result.nodal_mesh.nodes[:, 0], result.nodal_mesh.nodes[:, 1])
        rim = r > outer * fit * math.cos(math.pi / 24 / chords) * (1 - 1e-9)
        radial = np.einsum("nc,nc->n", result.displacement[0][rim, :2], result.nodal_mesh.nodes[rim, :2]) / r[rim]
        errors.append(abs(radial.mean() / exact - 1))
    print("K7", errors)
    assert errors[1] <= 1e-2 and errors[1] < errors[0]


def test_k7_the_reaction_carries_the_weight():
    document = D.loaded_wheel(7, size="25 mm", chords=4, wheel_body_force_density={"all": ["0 N/m^3", "-77 kN/m^3", "0 N/m^3"]})
    result = solved(document)
    weight = 77e3 * 7 * result.mesh.volumes().sum()
    reaction, moment = result.total_force("reaction_force")
    np.testing.assert_allclose(reaction, [0, weight, 0], atol=1e-9 * weight)
    summary = result.summary()
    assert abs(moment) < 1e-9 * weight and summary["harmonic_indices"] == [1]
    assert summary["reaction_force"]["values"][1] == pytest.approx(weight, rel=1e-9) and not any("vibrate" in note for note in summary["notes"])
    assert summary["mass"]["wheel"]["value"] == pytest.approx(7850 * 7 * result.mesh.volumes().sum())
    document["physics"]["wheel"]["angular_velocity"] = "10 rad/s"
    assert any("makes a spinning wheel vibrate" in note for note in solved(document).summary()["notes"])


@pytest.mark.parametrize("order", [1, 2])
def test_k8_a_force_on_one_blade_against_the_whole_wheel(order):
    """The wheel is meshed whole by turning the sector here, and solved without the symmetry."""
    count, force = 5, np.array([0.3e6, -0.8e6, 1.1e6])
    document = D.loaded_wheel(count, order=order, size="30 mm", chords=4, wheel_traction={"z1": {"2": ["0.3 MPa", "-0.8 MPa", "1.1 MPa"]}})
    result = solved(document)
    sector = result.mesh
    points, tets, loaded = [], [], None
    for j in range(count):
        a = 2 * math.pi * j / count
        turn = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
        if j == 2:
            loaded = sector.tagged_faces["z1"] + len(sector.nodes) * j
        points.append(sector.nodes @ turn.T)
        tets.append(sector.tets + len(sector.nodes) * j)
    points, tets = np.concatenate(points), np.concatenate(tets)
    _, first, where = np.unique(np.round(points / 1e-9), axis=0, return_index=True, return_inverse=True)
    where = where.ravel()
    nodes = points[first]
    whole = Mesh3D(nodes, where[tets])
    faces = whole.outward_boundary_faces()
    chosen = {tuple(sorted(f)) for f in where[loaded].tolist()}
    is_loaded = np.array([tuple(sorted(f)) in chosen for f in faces.tolist()])
    assert is_loaded.sum() == len(loaded)
    whole = Mesh3D(nodes, where[tets], tagged_faces={"loaded": faces[is_loaded], "rest": faces[~is_loaded]})
    mesh = QuadraticMesh3D(whole) if order == 2 else whole
    direct = solve_elasticity_3d(mesh, **STEEL, prescribed_displacement=held(mesh, 0.02, 20), traction={"loaded": force.tolist()})
    u = direct.displacement[where]
    n = len(sector.nodes)
    error = max(np.abs(result.displacement[j][:n] - u[n * j:n * (j + 1)]).max() for j in range(count)) / np.abs(u).max()
    print("K8", order, error)
    assert error <= 1e-8
    assert result.largest_displacement()[0] == 2 and list(result.harmonic_index) == [0, 1, 2]
    np.testing.assert_allclose(result.place(2, sector.nodes), points[2 * n:3 * n], atol=1e-15)


def test_k9_a_turned_wheel_and_the_reversed_axis():
    """Turning sector, load and wheel by a quarter turns the answer. About the reversed axis the sectors count the other way round."""
    def document(quarter=False, down=False):
        load = ["-0.8 MPa", "0.3 MPa", "0 MPa"] if not quarter else ["-0.3 MPa", "-0.8 MPa", "0 MPa"]
        out = D.loaded_wheel(6, start=math.pi / 2 if quarter else 0.0, order=1, size="25 mm", chords=4,
                             wheel_traction={"rim": {"5" if down else "1": load}}, rotation_axis=[0, 0, -1 if down else 1])
        return out
    first, down = solved(document()), solved(document(down=True))
    sector = first.mesh
    turned = type(sector)(np.column_stack([-sector.nodes[:, 1], sector.nodes[:, 0], sector.nodes[:, 2]]), sector.tets, region_names=sector.region_names,
                          regions=sector.regions, tagged_faces=sector.tagged_faces)
    quarter = solve_cyclic_elasticity3d(document(quarter=True), turned, verbose=False)
    scale = np.abs(first.displacement).max()
    moved = np.stack([-first.displacement[..., 1], first.displacement[..., 0], first.displacement[..., 2]], axis=-1)
    assert np.abs(quarter.displacement - moved).max() <= 1e-9 * scale
    if np.array_equal(down.mesh.nodes, sector.nodes):
        assert np.abs(down.displacement[[0, 5, 4, 3, 2, 1]] - first.displacement).max() <= 1e-9 * scale
    assert down.largest_displacement()[0] == 5 and down.largest_displacement()[2] == pytest.approx(first.largest_displacement()[2], rel=0.05)


REFUSED = {
    "supports": ({"supports": {"z0": "roller"}}, "rigid motion(s) free"),
    "temperature_rise": ({"temperature_rise": "5 K"}, "no thermal strain"),
    "mode_count": ({"mode_count": 3}, "a static type has no modes"),
    "angular_velocity": ({"angular_velocity": "-5 rad/s"}, "at least 0"),
    "wheel_traction.rim.6": ({"wheel_traction": {"rim": {"6": ["1 Pa", "0 Pa", "0 Pa"]}}}, '"0" to "5"'),
    "wheel_traction.rim.01": ({"wheel_traction": {"rim": {"01": ["1 Pa", "0 Pa", "0 Pa"]}}}, '"0" to "5"'),
    "wheel_traction.rim": ({"wheel_traction": {"rim": {"all": ["1 Pa", "0 Pa", "0 Pa"], "2": ["1 Pa", "0 Pa", "0 Pa"]}}}, "are not clear"),
    "wheel_traction.cut_low": ({"wheel_traction": {"cut_low": {"0": ["1 Pa", "0 Pa", "0 Pa"]}}}, "the next sector joins there"),
    "wheel_traction.nose": ({"wheel_traction": {"nose": {"0": ["1 Pa", "0 Pa", "0 Pa"]}}}, "no such face"),
    "wheel_traction.bore": ({"wheel_traction": {"bore": {"0": ["1 Pa", "0 Pa", "0 Pa"]}}}, "support 'bore' holds"),
    "gravitational_acceleration": ({"gravitational_acceleration": ["0 m/s^2", "-9.8 m/s^2", "0 m/s^2"]}, "wheel_body_force_density"),
    "": ({"angular_velocity": "0 rad/s"}, "no load, or only zeros"),
}


@pytest.mark.parametrize("key", REFUSED)
def test_k11_a_key_at_fault_is_named(key):
    change, words = REFUSED[key]
    document = D.loaded_wheel(6, order=1, size="40 mm", chords=3, **{**({} if key == "" else {"angular_velocity": "10 rad/s"}), **change})
    with pytest.raises(DocumentError) as caught:
        solved(document)
    assert caught.value.path == ("physics.wheel." + key).rstrip(".") and words in str(caught.value), str(caught.value)


def test_the_size_is_bounded_before_the_solve():
    from simcase import mechanics_cyclic_static3d as kind
    entry = Document.from_dict(D.loaded_wheel(100, blade=False, angular_velocity="10 rad/s", order=1)).si["physics"]["wheel"]
    kind._check_size(entry, 10_000, 40_000)
    with pytest.raises(DocumentError, match="hold 540,000,000 values"):
        kind._check_size({**entry, "sector_count": 1000}, 10_000, 45_000)
    with pytest.raises(DocumentError, match="the limit is 15,000"):
        kind._check_size(entry, 15_001, 10)


def test_the_density_is_needed_for_a_spin_only(tmp_path):
    document = D.loaded_wheel(6, order=1, size="40 mm", chords=3, wheel_traction={"rim": {"all": ["0 Pa", "0 Pa", "1 kPa"]}})
    del document["materials"]["steel"]["mass_density"]
    result = solved(document)
    result.save(tmp_path / "out")
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert summary["mass"] is None and summary["harmonic_indices"] == [0]
    assert summary["maximum_displacement"]["sector"] == 0, "all alike: the first is named"
    with np.load(tmp_path / "out" / "fields.npz") as saved:
        assert np.array_equal(saved["stress"], result.stress) and saved["von_mises_stress"].shape == result.stress.shape[:2]
    document["physics"]["wheel"]["angular_velocity"] = "10 rad/s"
    with pytest.raises(DocumentError) as caught:
        solved(document)
    assert caught.value.path == "materials.steel.mass_density"
