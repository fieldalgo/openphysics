# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""W-FSI-SOLID-CELLS and W-FSI-FLUID-CELLS of fsi.steady2d, and the estimates behind them.

The two limits were chosen on 150 random documents and judged on 200 others, where two of the registered criteria were
narrowly not met (docs/packages/simcase/fsi2d.md, "The mesh check")."""
import copy
import json
from pathlib import Path
import warnings

import numpy as np
import pytest

import galerkin.fsi as engine
from galerkin._p2_recovery import elastic_product, fluid_shares, green_strain, recovery_shares, strain_rate, viscous_product
from galerkin.core.quadrature import triangle_symmetric_rule
from galerkin import _p2_geometry as p2
from galerkin.mesh import Mesh
from simcase import Document, run

EXAMPLE = Path(__file__).resolve().parents[2]/"examples"/"simcase"/"fsi_flap_steady.json"
ACCEPTED = {"W-MAGNITUDE": "a random document"}


def square(n, skew=0.13):
    """n x n squares cut in two, the inner nodes moved, so that no symmetry hides a mistake."""
    x = np.linspace(0, 1, n + 1)
    X, Y = np.meshgrid(x, x, indexing="ij")
    inner = np.sin(np.pi*X)*np.sin(np.pi*Y)*skew/n
    nodes = np.column_stack([(X + inner*np.cos(9*Y)).ravel(), (Y + inner*np.sin(7*X)).ravel()])
    a = np.array([[i*(n + 1) + j for j in range(n)] for i in range(n)]).ravel()
    triangles = np.concatenate([np.stack([a, a + n + 1, a + n + 2], 1), np.stack([a, a + n + 2, a + 1], 1)])
    return Mesh(nodes, triangles, {})


def sampled(mesh, function):
    space = p2.space(mesh)
    nodes = np.asarray(mesh.nodes)
    points = np.concatenate([nodes, nodes[space.edges].mean(axis=1)])
    return space.edges, np.stack(function(points[:, 0], points[:, 1]), axis=1)


def test_the_energies_are_those_of_the_field():
    """The gradient's energy against the 12-point rule on the P2 gradients, and none left over for a linear strain:
    a P2 field with a continuous gradient is its own average."""
    mesh = square(4)
    edges, field = sampled(mesh, lambda x, y: (np.sin(2*x + y), x*y*y))
    for product in (viscous_product, elastic_product(0.4)):
        _error, energy, area, values = recovery_shares(mesh, edges, field, strain_rate, product)
        grad = p2.affine_geometry(mesh)[0]
        bary, weights = triangle_symmetric_rule(6)
        g = np.einsum("tqid,tic->tqcd", p2.basis_gradients(grad, bary), values)
        assert energy == pytest.approx(area*np.einsum("q,tq->t", weights, product(strain_rate(g), strain_rate(g))), rel=1e-12)
        edges, smooth = sampled(mesh, lambda x, y: (x*x - 3*x*y, 2*y*y + x))
        error, energy, _area, _values = recovery_shares(mesh, edges, smooth, strain_rate, product)
        assert error.sum() <= 1e-24*energy.sum()


def test_the_share_falls_by_16_when_the_cells_halve():
    """The jump of a P2 gradient is of second order for a smooth field, its energy of fourth; the numbering of the edges
    does not matter."""
    shares = []
    for n in (8, 16, 32):
        mesh = square(n)
        edges, field = sampled(mesh, lambda x, y: (np.sin(3*x)*np.cos(2*y), np.cos(x + 4*y)))
        error, energy, _area, _values = recovery_shares(mesh, edges, field, green_strain, elastic_product(0.3))
        shares.append(error.sum()/energy.sum())
        turn = np.random.default_rng(1).permutation(len(edges))
        nodes = len(mesh.nodes)
        other = recovery_shares(mesh, edges[turn][:, ::-1], np.concatenate([field[:nodes], field[nodes:][turn]]),
                                green_strain, elastic_product(0.3))
        assert other[0] == pytest.approx(error, rel=1e-9)
    assert 10 < shares[0]/shares[1] < 20 and 11 < shares[1]/shares[2] < 20


def test_a_rotation_carries_no_strain():
    """A body turned by 40 degrees and stretched by 1e-3: the energy is that of the stretch."""
    mesh = square(4)
    angle = np.radians(40)
    turn = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    gradient = turn@np.diag([1.001, 1.0]) - np.eye(2)
    edges, field = sampled(mesh, lambda x, y: tuple(gradient@np.stack([x, y])))
    _error, energy, _area, _values = recovery_shares(mesh, edges, field, green_strain, elastic_product(0.3))
    stretch = (1.001**2 - 1)/2
    assert energy.sum() == pytest.approx(stretch**2*(1 + 0.3/0.4), rel=1e-9)


def test_the_inertia_ratio_of_a_shear_flow():
    """u = (y, 0): |eps| = 1/sqrt 2, so the ratio is int y^2 / (sqrt 2 nu) = 1/(3 sqrt 2 nu); a fluid at rest gives 0."""
    mesh = square(24, skew=0.0)
    edges, u = sampled(mesh, lambda x, y: (y, 0*x))
    share, ratio = fluid_shares(mesh, edges, u, 1e-3)
    assert share <= 1e-24 and ratio == pytest.approx(1/(3*np.sqrt(2)*1e-3), rel=1e-3)
    assert fluid_shares(mesh, edges, 0*u, 1e-3) == (0.0, 0.0)


def document(domain, solid, young, poisson, inlet, viscosity, held, probe, size, cells, walls=("bottom",)):
    """A channel in mm with water-like density; ``solid`` (name, x, y, w, h), ``cells`` the size in the solid."""
    name, x, y, w, h = solid
    zero = ["0 m/s", "0 m/s"]
    return {
        "openphysics": "0.3", "name": "mesh warnings",
        "geometry": {"version": 1, "components": {"channel": {
            "dimension": "2d", "length_unit": "mm", "depth": None,
            "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), (0, domain[0], 0, domain[1]))),
            "background": {"material": "liquid"},
            "features": [{"name": name, "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": "soft"}]}}},
        "materials": {
            "liquid": {"mass_density": "1000 kg/m^3", "dynamic_viscosity": {"value": viscosity, "accept": ACCEPTED},
                       "source": "document value"},
            "soft": {"youngs_modulus": {"value": young, "accept": ACCEPTED}, "poisson_ratio": poisson,
                     "source": "document value"}},
        "physics": {"fsi": {
            "type": "fsi.steady2d", "solid_regions": [name],
            "prescribed_velocity": {**{wall: zero for wall in walls}, "left": [inlet, "0 m/s"]},
            "prescribed_displacement": {side: ["0 m", "0 m"] for side in held},
            "displacement_probes": {"point": [f"{probe[0]} mm", f"{probe[1]} mm"]}}},
        "mesh": {"element_size": size, "controls": [{"select": name, "element_size": cells}]},
        "study": {"type": "single"}}


def roof(cells):
    """An elastic roof 4 mm thick over a channel 20 mm high and 200 mm long, held at both ends."""
    return document((200, 24), ("roof", 0, 20, 200, 4), "1 MPa", 0.499, "1 mm/s", "1 Pa s", ("left", "right"), (100, 20),
                    "10 mm", cells)


def flap(inlet, young="100 MPa"):
    """A stiff flap that leaves a gap of 7 mm in a channel 20 mm high, on cells of 6 mm."""
    return document((120, 20), ("flap", 30, 0, 4, 13), young, 0.38, inlet, "0.001 Pa s", ("bottom",), (32, 13), "6 mm", "2 mm",
                    ("bottom", "top"))


def solved(data):
    return run(Document.from_dict(data), verbose=False)


def codes(result):
    return [d["code"] for d in result.summary()["diagnostics"] if d["code"].endswith("-CELLS")]


def test_the_example_is_silent_and_gives_its_numbers():
    result = solved(json.loads(EXAMPLE.read_text(encoding="utf-8")))
    check = result.summary()["mesh_check"]
    assert codes(result) == [] and set(check) == {
        "solid_recovery_share", "fluid_recovery_share", "fluid_inertia_ratio", "interface_work_ratio"}
    assert check["solid_recovery_share"] < 0.02 and check["fluid_recovery_share"]*check["fluid_inertia_ratio"] < 0.35
    assert check["interface_work_ratio"] > 0.6 and not [d for d in result.summary()["diagnostics"] if "BALANCED" in d["code"]]


def test_a_nearly_incompressible_roof_one_long_cell_thick_is_told():
    """As the message says, two cells through the thickness take the warning away; the roof then bends further."""
    coarse, fine = solved(roof("10 mm")), solved(roof("2 mm"))
    assert codes(coarse) == ["W-FSI-SOLID-CELLS"] and codes(fine) == []
    found = next(d for d in coarse.summary()["diagnostics"] if d["code"] == "W-FSI-SOLID-CELLS")
    assert found["path"] == "mesh.element_size" and "'roof'" in found["message"]
    rise = [r.summary()["displacement_probes"]["point"]["values"][1] for r in (coarse, fine)]
    assert 0 < rise[0] < 0.95*rise[1]


def test_a_fast_flow_on_coarse_cells_is_told_and_a_slow_one_is_not():
    """Reynolds number 60 and 0.06 on the channel height, on the same mesh."""
    assert codes(solved(flap("3 mm/s"))) == ["W-FSI-FLUID-CELLS"]
    assert codes(solved(flap("3e-6 m/s", young="1 MPa"))) == []


def test_a_plate_along_the_flow_is_told_that_its_loads_cancel():
    """Off the middle of the channel the pressures on its two sides differ a little; the drag does not bend it."""
    plate = document((60, 20), ("plate", 0, 7, 20, 1.5), "1 kPa", 0.3, "5 mm/s", "0.01 Pa s", ("left",), (19.9, 7.7), "2.5 mm", "1 mm",
                     ("bottom", "top"))
    summary = solved(plate).summary()
    found = [d for d in summary["diagnostics"] if d["code"] == "I-FSI-BALANCED-LOAD"]
    assert summary["mesh_check"]["interface_work_ratio"] < 0.8
    assert len(found) == 1 and found[0]["path"] == "physics.fsi" and "small difference" in found[0]["message"]


def test_a_far_outlet_does_not_hide_that_the_load_pushes_one_way():
    """A pressure common to both faces of a flap does work in and out. It is higher the longer the channel behind it, and with it
    the share of the work that adds up fell from 0.97 to 0.22, though the flap bends as before."""
    results = [solved(document((30 + behind, 20), ("flap", 30, 0, 2, 6), "105 kPa", 0.3, "50 mm/s", "0.1 Pa s", ("bottom",), (31, 6),
                               "3 mm", "1.33 mm", ("bottom", "top"))) for behind in (30, 300)]
    bent = [r.summary()["displacement_probes"]["point"]["values"][0] for r in results]
    assert bent[0] == pytest.approx(bent[1], rel=0.05)
    for result in results:
        force, moved = (np.asarray(x) for x in (result.solved.interface_force, result.solved.solid.displacement))
        assert result.summary()["mesh_check"]["interface_work_ratio"] > 0.9
        assert not [d for d in result.summary()["diagnostics"] if d["code"] == "I-FSI-BALANCED-LOAD"]
    assert abs(np.sum(force*moved)) < 0.4*np.sum(np.abs(force*moved))


def test_the_estimates_do_not_depend_on_the_length_unit():
    data = flap("3 mm/s")
    other = copy.deepcopy(data)
    component = other["geometry"]["components"]["channel"]
    component["length_unit"] = "um"
    component["domain"] = {k: v*1000 for k, v in component["domain"].items()}
    for feature in component["features"]:
        feature.update({k: feature[k]*1000 for k in ("x", "y", "w", "h")})
    a, b = (solved(d).summary() for d in (data, other))
    assert [d["code"] for d in a["diagnostics"]] == [d["code"] for d in b["diagnostics"]]
    for name, value in a["mesh_check"].items():
        assert b["mesh_check"][name] == pytest.approx(value, rel=1e-9)


def test_other_warnings_of_the_engine_pass_through(monkeypatch):
    original = engine.solve_fsi_steady_2d

    def noisy(*args, **kwargs):
        warnings.warn("something else", RuntimeWarning, stacklevel=2)
        return original(*args, **kwargs)
    monkeypatch.setattr(engine, "solve_fsi_steady_2d", noisy)
    with pytest.warns(RuntimeWarning, match="something else"):
        solved(json.loads(EXAMPLE.read_text(encoding="utf-8")))
