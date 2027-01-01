# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.phase_field_fracture3d``: phase-field brittle fracture of a 3d component along load factors.

The type connects a document to ``galerkin.phase_field_fracture3d.solve_phase_field_fracture_3d``, whose physics
its own tests check. Checks registered before the implementation (2026-12-23):

- S1: the shipped example through ``simcase.run`` against the engine called by this test on the same mesh with
  arguments it builds itself (held nodes, supports, loads): SHA-256 of every result array equal; also on the mesh
  read back from the saved files.
- S2: the same body in mm and in m: displacement, damage and reactions within 1e-10 relative (damage absolute).
- S3: the homogeneous bar of the engine's T2 (AT1 and AT2) as a document: the stress of every step against the
  closed form, 1e-8 relative.
- S4: the edge-cracked slab (uz = 0 on both faces, a = 0.3 mm, l/a = 0.2, at most 20,000 tetrahedra) loaded in one
  step to 0.8 and 1.3 of the Griffith displacement of a sharp notch on the 2D section (galerkin.fracture's
  J-integral): the crack front has not advanced 2 l at 0.8 and has at 1.3, both models (slow).
- S5: the codes and paths of the refusals and warnings, the storage and cost estimates (forced by a small
  maximum_saved_bytes and by meshes above 50,000 and 200,000 tetrahedra, checked by
  ``check_phase_field_fracture3d`` without a solve), the engine's warnings as diagnostics, a stopped path; also the
  crossed tetrahedra held at d = 1 and a confined compressed body that the spectral split leaves undamaged.
- S6: the saved files, the result format, the unit of every saved field; the per-step reactions sum to the
  engine's; for each save_history the uncompressed fields.npz within 1 % plus 64 kB of the estimate; the cost
  estimate within a factor 3 of the measured time per staggered iteration (a recorded measurement: the test asserts
  the counts the estimate rests on, which do not depend on the machine).

The review: K1, the engine's closing-crack and band-locking warnings as W-CRACK-CLOSING and W-BAND-LOCKING at the
split, once per run also when the path stops (a pressed block of 192 tetrahedra with split "none"); K2, simcase run
--strict refuses every warning the run adds and passes with accept for each; A, the initial crack held as large as
written (each edge inside the body moved in by the hold radius; a joint stays), with a reaction gate on two meshes.

Every test of the shipped example (its solve is shared through a module fixture) is slow; by default S1 and S6 run on
the 0.1 mm mesh of S2 with the same criteria, and review A's hold on the shipped mesh without the solve.
"""
import copy
import hashlib
import json
import sys
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pytest

import galerkin.phase_field_fracture3d as engine3d
from galerkin.mesh3d import Mesh3D
from galerkin.phase_field_fracture3d import solve_phase_field_fracture_3d
from physmat import units
from simcase import Document, DocumentError, examples, run
from simcase import mechanics_fracture3d as kind

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "phase_field_edge_crack3d.json"
MM = 1e-3
E, NU, GC = 70e9, 0.22, 8.0
A, T = 0.3 * MM, 0.1 * MM
ARRAYS = ("load_factor", "displacement_history", "damage_history", "reaction_force_history", "strain_energy",
          "fracture_energy", "external_work", "staggered_iterations", "staggered_damage_change", "resolution",
          "linear_iterations", "displacement", "damage", "stress")


def example():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def entry(data):
    (p,) = data["physics"].values()
    return p


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a)).tobytes()).hexdigest()


def refused(data, run_it=False):
    with pytest.raises(DocumentError) as err:
        doc = Document.from_dict(data)
        doc.validate()
        if run_it:
            run(doc, verbose=False)
    return err.value


def codes(exc):
    """The error codes and paths of a refusal (the info and warning diagnostics beside them left out)."""
    found = [(d.code, d.path) for d in exc.diagnostics if d.code.startswith("E-")] if exc.diagnostics else []
    return found or [(exc.code, exc.path)]


def no_engine(monkeypatch):
    def fail():
        raise AssertionError("the engine ran")
    monkeypatch.setattr(kind, "engine", fail)


def checked(data):
    """``check_phase_field_fracture3d`` on the document's own mesh: nothing is solved."""
    return kind.check_phase_field_fracture3d(data, kind.fracture3d_mesh(data))


def diagnostics(result):
    return [(d.code, d.path) for d in result.doc.diagnostics]


def _containing(nodes, tets, a, t):
    """The tetrahedra that contain one of a grid of points just above and below the rectangle 0 <= x <= a, y = 0,
    0 <= z <= t (barycentric coordinates >= -1e-12)."""
    xs, zs = np.linspace(1e-9, a - 1e-9, 61), np.linspace(1e-9, t - 1e-9, 21)
    grid = np.array([(x, 0.0, z) for x in xs for z in zs])
    points = np.vstack([grid + [0, 1e-10, 0], grid - [0, 1e-10, 0]])
    c = nodes[tets]
    inv = np.linalg.inv(np.stack([c[:, 1] - c[:, 0], c[:, 2] - c[:, 0], c[:, 3] - c[:, 0]], axis=-1))
    crossed = set()
    for q in points:
        lam = np.einsum("tij,tj->ti", inv, q - c[:, 0])
        inside = (lam >= -1e-12).all(axis=1) & (lam.sum(axis=1) <= 1 + 1e-12)
        crossed.update(np.flatnonzero(inside).tolist())
    return np.array(sorted(crossed))


def independent_hold(mesh, a=A, t=T):
    """The nodes the registration holds for the rectangle 0 <= x <= a, y = 0, 0 <= z <= t, found another way: the
    tetrahedra containing a grid of points just above and below the rectangle, their longest edge r, and every node
    within r (the rectangle's own distance formula) of the rectangle with its one edge inside the body, x = a, moved
    in to x = a - r (its other edges lie on the boundary). Also returns the tetrahedra the held part contains, and
    r."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    tets = np.asarray(mesh.tets)
    crossed = _containing(nodes, tets, a, t)
    q = nodes[tets][crossed]
    r = max(np.linalg.norm(q[:, i] - q[:, j], axis=1).max() for i in range(4) for j in range(i + 1, 4))
    front = a - r
    dx = np.maximum(0.0, np.maximum(nodes[:, 0] - front, -nodes[:, 0]))
    dz = np.maximum(0.0, np.maximum(nodes[:, 2] - t, -nodes[:, 2]))
    distance = np.sqrt(nodes[:, 1] ** 2 + dx ** 2 + dz ** 2)
    return np.flatnonzero(distance <= r * (1 + 1e-12)), _containing(nodes, tets, front, t), r


def engine_on(mesh, held, *, top=20e-9, factors=(0.5, 1.0), model="AT2", split="volumetric-deviatoric",
              ell=0.2 * MM, **extra):
    """The engine with the test's own arguments: the bottom held in x, y and z, both z faces in z, the top raised."""
    prescribed = {("bottom", c): 0.0 for c in range(3)}
    prescribed.update({("z0", 2): 0.0, ("z1", 2): 0.0, ("top", 1): top})
    with warnings.catch_warnings(record=True):            # recorded (the document's run maps them), not shown
        warnings.simplefilter("always")
        return solve_phase_field_fracture_3d(
            mesh, youngs_modulus=E, poisson_ratio=NU, critical_energy_release_rate=GC, length_scale=ell,
            prescribed_displacement=prescribed, load_factors=list(factors), model=model, split=split,
            prescribed_damage={int(n): 1.0 for n in held}, **extra)


def longest(mesh):
    return float(kind.longest_edges(np.asarray(mesh.nodes), np.asarray(mesh.tets)).max())


# ------------------------------------------------------------------------------------------------ S1

@pytest.fixture(scope="module")
def shipped_run():
    data = example()
    assert data == examples.EXAMPLES["phase_field_edge_crack3d"]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = run(Document.from_dict(data), verbose=False)
    return result, caught


@pytest.fixture(scope="module")
def shipped(shipped_run):
    return shipped_run[0]


def coarse_document():
    return small(factors=(0.5, 1.0))


@pytest.fixture(scope="module")
def coarse():
    """The example on the 0.1 mm mesh at l = 0.3 mm of S2, both steps: the default run's S1 and S6 checks; the shipped
    0.07 mm example, the registered case, is solved only by the slow tests."""
    return run(Document.from_dict(coarse_document()), verbose=False)


@pytest.mark.slow
def test_s1_the_shipped_example_runs_without_a_warning(shipped_run):
    result, caught = shipped_run
    assert not [c for c in diagnostics(result) if c[0].startswith("W-")], diagnostics(result)
    assert not caught, [str(w.message) for w in caught]
    assert longest(result.mesh) <= 0.5 * 0.2 * MM
    assert int(result.mesh.num_tets) <= 20_000
    assert ("I-PHASE-FIELD-COST", "mesh") in diagnostics(result)
    assert ("I-PHASE-FIELD-STORAGE", "physics.crack.save_history") in diagnostics(result)


def equals_the_engine(result, ell, factors):
    """S1: the document's held nodes are the test's own, and every result array has the SHA-256 of the engine called
    with the test's own arguments; returns the held nodes and the crossed tetrahedra."""
    mesh = result.mesh
    held, crossed, _r = independent_hold(mesh)
    assert np.array_equal(result.held_nodes(), held)
    args = result.solver_arguments
    assert args["split"] == "volumetric-deviatoric" and args["model"] == "AT2"
    assert args["length_scale"] == ell and args["critical_energy_release_rate"] == GC
    assert args["load_factors"] == list(factors)
    mine = engine_on(mesh, held, factors=factors, ell=ell)
    for key in ARRAYS:
        assert digest(getattr(mine, key)) == digest(getattr(result.solid, key)), key
    return held, crossed


@pytest.mark.slow
def test_s1_the_example_equals_the_engine_called_with_the_tests_own_arguments(shipped):
    held, crossed = equals_the_engine(shipped, 0.2 * MM, (0.5, 1.0))
    assert len(crossed) > 20 and len(held) > 20


def test_s1_on_a_coarser_mesh_the_document_equals_the_engine(coarse):
    """S1 on the 0.1 mm mesh at l = 0.3 mm of S2 (the shipped 0.07 mm mesh is the slow tests): the same SHA-256
    equality of every array, both steps, and every tetrahedron the held part crosses broken at every step."""
    held, crossed = equals_the_engine(coarse, 0.3 * MM, (0.5, 1.0))
    assert len(crossed) > 0 and len(held) > 0
    nodes = np.unique(np.asarray(coarse.mesh.tets)[crossed])
    assert np.all(coarse.solid.damage_history[:, nodes] == 1.0)


@pytest.mark.slow
def test_s1_every_tetrahedron_the_held_part_crosses_is_broken_at_every_step(shipped):
    _held, crossed, _r = independent_hold(shipped.mesh)
    nodes = np.unique(np.asarray(shipped.mesh.tets)[crossed])
    assert np.all(shipped.solid.damage_history[:, nodes] == 1.0)


@pytest.mark.slow
def test_s1_the_saved_mesh_read_back_gives_the_same_arrays(shipped, tmp_path):
    shipped.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz", allow_pickle=False) as f:
        nodes, tets = f["node_coordinates"], f["tetrahedra"]
        held = np.flatnonzero(f["initial_damage"] == 1.0)
        saved = {k: f[k] for k in ("displacement", "damage_history")}
    boundary = {"bottom": np.flatnonzero(nodes[:, 1] == -1 * MM), "top": np.flatnonzero(nodes[:, 1] == 1 * MM),
                "z0": np.flatnonzero(nodes[:, 2] == 0.0), "z1": np.flatnonzero(nodes[:, 2] == T)}
    assert np.array_equal(boundary["bottom"], np.unique(shipped.mesh.boundary["bottom"]))
    mine = engine_on(Mesh3D(nodes, tets, boundary), held)
    assert digest(mine.displacement) == digest(saved["displacement"])
    assert digest(mine.damage_history) == digest(saved["damage_history"])


# ------------------------------------------------------------------------------------------------ S2

def small(unit="mm", factors=(0.5,), **extra):
    """The example on a 0.1 mm mesh at l = 0.3 mm, with its numbers in mm or in m."""
    data = example()
    p = entry(data)
    p["length_scale"] = "0.3 mm"
    p["load_factors"] = {"values": [float(f) for f in factors]}
    data["mesh"] = {"element_size": "0.1 mm"}
    if unit == "m":
        comp = data["geometry"]["components"]["slab"]
        comp["length_unit"] = "m"
        comp["domain"] = {k: v * MM for k, v in comp["domain"].items()}
        comp["features"][0]["layers"][0]["thickness"] = 0.1 * MM
        p["length_scale"] = "0.0003 m"
        p["initial_cracks"] = [{"polygon": [[f"{v * MM!r} m" for v in point] for point in
                                            ((0, 0, 0), (0.3, 0, 0), (0.3, 0, 0.1), (0, 0, 0.1))]}]
        p["prescribed_displacement"]["top"]["y"] = "2e-08 m"
        data["mesh"] = {"element_size": "0.0001 m"}
    p.update(extra)
    return data


def test_s2_millimetres_and_metres_give_the_same_solution():
    a = run(Document.from_dict(small("mm")), verbose=False)
    b = run(Document.from_dict(small("m")), verbose=False)
    assert np.array_equal(a.mesh.tets, b.mesh.tets)
    assert np.abs(a.mesh.nodes - b.mesh.nodes).max() <= 1e-10 * np.abs(a.mesh.nodes).max()
    assert a.solver_arguments["length_scale"] == b.solver_arguments["length_scale"] == 3e-4
    for key in ("displacement_history", "reaction_force_history"):
        x, y = getattr(a.solid, key), getattr(b.solid, key)
        assert np.abs(x - y).max() <= 1e-10 * np.abs(x).max(), key
    assert np.abs(a.solid.damage_history - b.solid.damage_history).max() <= 1e-10
    ra, rb = a.reaction_by_boundary(), b.reaction_by_boundary()
    for name in ra:
        assert np.abs(ra[name] - rb[name]).max() <= 1e-10 * max(np.abs(ra[name]).max(), 1e-300), name


# ------------------------------------------------------------------------------------------------ S3

ELL = 1 * MM
E_BAR, GC_BAR = 210e9, 2.7e3


def bar(model, factors, **extra):
    """The engine's T2 bar as a document: 0.5 x 0.25 x 0.25 mm, l = 1 mm, nu = 0, rollers on left, bottom and z0,
    the right end moved by L times each load factor (the load factor is the strain)."""
    physics = {"type": "mechanics.phase_field_fracture3d", "crack_density": model, "split": "none",
               "length_scale": "1 mm", "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
               "prescribed_displacement": {"right": {"x": "0.5 mm"}},
               "load_factors": {"values": [float(f) for f in factors]}, "residual_stiffness": 0,
               "damage_tolerance": 1e-12, "energy_tolerance": 1e-14}
    physics.update(extra)
    return {"openphysics": "0.3", "name": "bar",
            "geometry": {"version": 1, "components": {"bar": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 0.5, "ymin": 0, "ymax": 0.25, "zmin": 0, "zmax": 0.25},
                "background": {"material": None},
                "features": [{"name": "bar", "type": "layers", "z0": 0,
                              "layers": [{"name": "glass", "thickness": 0.25, "material": "glass"}]}]}}},
            "materials": {"glass": {"youngs_modulus": "210 GPa", "poisson_ratio": 0,
                                    "critical_energy_release_rate": "2.7 kN/m"}},
            "physics": {"bar": physics}, "mesh": {"element_size": "0.125 mm"}}


def critical_strain(model):
    return np.sqrt(GC_BAR / (3 * E_BAR * ELL)) if model == "AT2" else np.sqrt(3 * GC_BAR / (8 * E_BAR * ELL))


def homogeneous_damage(model, eps):
    if model == "AT2":
        return E_BAR * eps ** 2 * ELL / (E_BAR * eps ** 2 * ELL + GC_BAR)
    return max(0.0, 1 - 3 * GC_BAR / (8 * E_BAR * ELL * eps ** 2)) if eps > 0 else 0.0


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_s3_the_homogeneous_bar_document_follows_the_closed_form(model):
    ec = critical_strain(model)
    path = (list(np.linspace(0, 4 * ec, 41)[1:]) + list(np.linspace(4 * ec, 0, 11)[1:])
            + list(np.linspace(0, 4.5 * ec, 21)[1:]))
    result = run(Document.from_dict(bar(model, path)), verbose=False)
    steps = result.summary()["steps"]
    floor = (9 / 16) * np.sqrt(E_BAR * GC_BAR / (3 * ELL)) * 1e-6
    envelope = 0.0
    for k, eps in enumerate(path):
        envelope = max(envelope, homogeneous_damage(model, eps))
        sigma = (1 - envelope) ** 2 * E_BAR * eps
        force = steps[k]["reaction_force"]["right"]["values"][0]
        assert abs(force / (0.25 * MM) ** 2 - sigma) <= 1e-8 * max(abs(sigma), floor), (k, force, sigma)
        assert np.abs(result.solid.damage_history[k] - envelope).max() <= 1e-8
    # the bar is smaller than four length scales and passes the uniform strength: both warnings are diagnostics
    found = diagnostics(result)
    assert ("W-LENGTH-SCALE", "physics.bar.length_scale") in found
    assert ("W-STRENGTH", "physics.bar.length_scale") in found


# ------------------------------------------------------------------------------------------------ S4

def griffith_displacement(n=100, unit=1e-6):
    """U_c = U sqrt(Gc / J(U)) of the slab's plane-strain section with a sharp notch (faces 1e-12 m apart, sharing
    the tip) on a uniform n x 2n grid, J from galerkin.fracture.crack_tip_integrals on the annulus 0.05 to 0.15 mm;
    bottom held in x and y, top raised (x free), as the document holds the slab."""
    from galerkin.elasticity import solve_elasticity
    from galerkin.fracture import crack_tip_integrals
    from galerkin.mesh import Mesh, rectangle_mesh
    m = rectangle_mesh(1 * MM, 2 * MM, n, 2 * n)
    p = m.nodes.copy()
    p[:, 1] -= 1 * MM
    tri = m.triangles.copy()
    line = np.flatnonzero(np.isclose(p[:, 1], 0, atol=1e-12) & (p[:, 0] < A - 1e-12))
    tip = int(np.flatnonzero(np.isclose(p[:, 1], 0, atol=1e-12) & np.isclose(p[:, 0], A, atol=1e-12))[0])
    copies = {int(k): len(p) + i for i, k in enumerate(line)}
    p = np.vstack([p, p[line] + [0.0, 1e-12]])
    for t in np.flatnonzero(m.nodes[m.triangles].mean(axis=1)[:, 1] > 1 * MM):
        tri[t] = [copies.get(int(k), int(k)) for k in tri[t]]
    mesh = Mesh(p, tri, dict(m.boundary), dict(m.boundary_edges))
    solved = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain",
                              prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): unit})
    j = crack_tip_integrals(solved, mesh, position=tuple(mesh.nodes[tip]), crack_direction=(1.0, 0.0),
                            youngs_modulus=E, poisson_ratio=NU, plane="strain",
                            integration_annulus_radii=[(0.05 * MM, 0.15 * MM)]).j_integral[0]
    return unit * np.sqrt(GC / j)


S4_ELL = 0.06 * MM


def gate_document(model, top):
    """The registered S4 slab (l/a = 0.2) on the meshloom route: 0.1 mm away from the crack line, 0.02 mm in a zone
    0.12 mm tall along it; the top raised by ``top`` in one step."""
    data = {"openphysics": "0.3", "name": "Edge-cracked slab in tension",
            "geometry": {"version": 1, "components": {"slab": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 1, "ymin": -1, "ymax": 1, "zmin": 0, "zmax": 0.1},
                "background": {"material": "glass"},
                "features": [{"name": "zone", "type": "box", "xmin": 0, "xmax": 1, "ymin": -0.06, "ymax": 0.06,
                              "zmin": 0, "zmax": 0.1, "material": "glass"}]}}},
            "materials": {"glass": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.22,
                                    "critical_energy_release_rate": "8 N/m"}},
            "physics": {"crack": {"type": "mechanics.phase_field_fracture3d", "crack_density": model,
                                  "split": "none", "length_scale": "0.06 mm",
                                  "supports": {"y0": "fixed", "z0": "roller", "z1": "roller"},
                                  "prescribed_displacement": {"y1": {"y": f"{float(top / MM)!r} mm"}},
                                  "initial_cracks": [{"polygon": [["0 mm", "0 mm", "0 mm"], ["0.3 mm", "0 mm", "0 mm"],
                                                                  ["0.3 mm", "0 mm", "0.1 mm"],
                                                                  ["0 mm", "0 mm", "0.1 mm"]]}],
                                  "load_factors": {"values": [1.0]}, "staggered_iteration_limit": 20000,
                                  "save_history": "none"}},
            "mesh": {"element_size": "0.1 mm",
                     "controls": [{"select": {"feature": "zone"}, "element_size": "0.02 mm"}]}}
    return data


def tip_advance(result):
    """The registered front rule: the largest x of a node with damage >= 0.9 outside the held band, less a, in l
    (0 when no such node)."""
    held = np.zeros(int(result.mesh.num_nodes), dtype=bool)
    held[result.held_nodes()] = True
    hit = (result.damage >= 0.9) & ~held
    if not hit.any():
        return 0.0
    return (float(np.asarray(result.mesh.nodes)[hit, 0].max()) - A) / S4_ELL


@pytest.mark.slow
@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_s4_the_document_crack_runs_between_0_8_and_1_3_of_the_griffith_load(model):
    u_c = griffith_displacement()
    advance = {}
    for s in (0.8, 1.3):
        result = run(Document.from_dict(gate_document(model, s * u_c)), verbose=False)
        assert int(result.mesh.num_tets) <= 20_000
        advance[s] = tip_advance(result)
        print(f"S4 {model} {s}: U_c {u_c:.6g} m, {int(result.mesh.num_tets)} tetrahedra, advance {advance[s]:.3f} l, "
              f"{int(result.solid.staggered_iterations[0])} staggered iterations, {result.timings['solve']:.1f} s, "
              f"{result.seconds_per_iteration:.3g} s per iteration against "
              f"{result.cost['seconds_per_iteration']:.3g} s estimated")
    assert advance[0.8] < 2 and advance[1.3] >= 2, advance


# ------------------------------------------------------------------------------------------------ S5

@pytest.mark.parametrize("key", ["length_scale", "crack_density", "split", "load_factors"])
def test_s5_a_missing_required_key_is_refused_by_name(key):
    data = example()
    del entry(data)[key]
    assert ("E-KEY-MISSING", f"physics.crack.{key}") in codes(refused(data))


def test_s5_a_missing_toughness_or_support_is_refused_by_name():
    data = example()
    del data["materials"]["glass"]["critical_energy_release_rate"]
    assert codes(refused(data)) == [("E-KEY-MISSING", "materials.glass.critical_energy_release_rate")]
    data = example()
    del entry(data)["supports"]
    del entry(data)["prescribed_displacement"]
    assert codes(refused(data)) == [("E-KEY-MISSING", "physics.crack.supports")]


@pytest.mark.parametrize("key,value,code", [
    ("color", "red", "E-KEY-UNKNOWN"),
    ("length_scale", "1 Pa", "E-UNIT-DIMENSION"),
    ("length_scale", True, None),
    ("split", "tension", None),
    ("save_history", "every", None),
    ("linear_solver", "cholesky", None),
    ("plane", "strain", "E-CONTRACT"),
    ("staggered_scheme", "over-relaxed", "E-CONTRACT"),
    ("body_force_density", ["0 N/m^3", "0 N/m^3", "1 N/m^3"], "E-CONTRACT"),
    ("youngs_modulus", "1 GPa", "E-CONTRACT")])
def test_s5_unknown_keys_wrong_units_and_values_are_refused(key, value, code):
    data = example()
    entry(data)[key] = value
    found = codes(refused(data))
    assert found and all(path.startswith(f"physics.crack.{key}") for _code, path in found), found
    if code is not None:
        assert found[0][0] == code, found


def test_s5_a_second_material_and_a_traction_on_a_held_component_are_refused():
    data = example()
    comp = data["geometry"]["components"]["slab"]
    comp["features"][0]["layers"] = [{"name": "glass", "thickness": 0.05, "material": "glass"},
                                     {"name": "other", "thickness": 0.05, "material": "other"}]
    data["materials"]["other"] = dict(data["materials"]["glass"])
    assert codes(refused(data)) == [("E-CONTRACT", "materials")]
    data = example()
    entry(data)["traction"] = {"top": ["0 Pa", "1 Pa", "0 Pa"]}
    assert codes(refused(data)) == [("E-CONTRACT", "physics.crack.traction.top")]


def polygon(*points):
    return {"polygon": [[f"{v} mm" for v in point] for point in points]}


@pytest.mark.parametrize("crack,what", [
    (polygon((0, 0, 0), (1.2, 0, 0), (1.2, 0, 0.1), (0, 0, 0.1)), "outside"),
    (polygon((0, 0, 0), (0.3, 0, 0), (0.3, 0.01, 0.1), (0, 0, 0.1)), "not planar"),
    (polygon((0, 0, 0), (0.3, 0, 0.1), (0.3, 0, 0), (0, 0, 0.1)), "not convex"),
    (polygon((0, 0, 0), (0.3, 0, 0)), "two vertices"),
    (polygon((0, 0, 0), (0.1, 0, 0), (0.3, 0, 0)), "no area")])
def test_s5_a_crack_outside_the_domain_or_not_a_planar_convex_polygon_is_refused_before_meshing(crack, what):
    data = example()
    entry(data)["initial_cracks"] = [crack]
    found = codes(refused(data))
    assert found[0][0] == "E-DOMAIN" and found[0][1].startswith("physics.crack.initial_cracks[0]"), (what, found)


def test_s5_too_many_cracks_or_load_factors_are_refused():
    data = example()
    entry(data)["initial_cracks"] = entry(data)["initial_cracks"] * 21
    assert codes(refused(data)) == [("E-DOMAIN", "physics.crack.initial_cracks")]
    data = example()
    entry(data)["load_factors"] = {"values": [1.0] * 501}
    assert codes(refused(data)) == [("E-DOMAIN", "physics.crack.load_factors")]


def test_s5_amg_cg_without_pyamg_names_the_extra(monkeypatch):
    data = example()
    entry(data)["linear_solver"] = "amg-cg"
    monkeypatch.setitem(sys.modules, "pyamg", None)
    exc = refused(data)
    assert codes(exc) == [("E-CONTRACT", "physics.crack.linear_solver")] and "galerkin[amg]" in str(exc)


def test_s5_a_crack_across_a_void_is_refused_before_the_solve(monkeypatch):
    pytest.importorskip("meshloom")
    no_engine(monkeypatch)
    data = gate_document("AT2", 1e-8)
    comp = data["geometry"]["components"]["slab"]
    comp["features"] = [{"name": "hole", "type": "box", "xmin": 0.5, "xmax": 0.7, "ymin": -0.1, "ymax": 0.1,
                         "zmin": 0, "zmax": 0.1, "material": None}]
    data["mesh"] = {"element_size": "0.1 mm"}
    entry(data)["length_scale"] = "0.3 mm"
    entry(data)["initial_cracks"] = [polygon((0.3, 0, 0), (0.8, 0, 0), (0.8, 0, 0.1), (0.3, 0, 0.1))]
    assert codes(refused(data, run_it=True)) == [("E-DOMAIN", "physics.crack.initial_cracks[0]")]


def test_s5_above_200000_tetrahedra_is_refused_and_names_the_engine_bound(monkeypatch):
    no_engine(monkeypatch)
    data = small()
    data["mesh"] = {"element_size": "0.02 mm"}
    mesh = kind.fracture3d_mesh(data)
    assert 200_000 < mesh.num_tets <= 600_000
    with pytest.raises(DocumentError) as err:
        kind.check_phase_field_fracture3d(data, mesh)
    assert (err.value.code, err.value.path) == ("E-DOMAIN", "mesh.element_size")
    assert "600,000" in str(err.value) and "solve_phase_field_fracture_3d" in str(err.value)


def test_s5_above_50000_tetrahedra_the_cost_warns_and_names_the_practical_size():
    data = small()
    data["mesh"] = {"element_size": "0.03 mm"}
    out = checked(data)
    assert 50_000 < out["cost"]["tetrahedra"] <= 200_000
    found = {d.code: d for d in out["diagnostics"]}
    assert found["W-PHASE-FIELD-COST"].path == "mesh"
    words = found["W-PHASE-FIELD-COST"].message
    assert "more than 50,000 tetrahedra" in words and kind.MACHINE in words
    info = found["I-PHASE-FIELD-COST"].message
    # every sentence that gives an estimated time says what it is based on
    assert info.count(kind.MACHINE) == 2 and "s per staggered iteration" in info
    # the onset estimate: 2000 iterations at the table's rate
    assert out["cost"]["onset_seconds"] == pytest.approx(2000 * out["cost"]["seconds_per_iteration"], rel=1e-15)


def test_s5_the_cost_warning_is_acknowledged_by_accept():
    data = small()
    data["mesh"] = {"element_size": "0.03 mm"}
    entry(data)["accept"] = {"W-PHASE-FIELD-COST": "a planned long run"}
    found = {d.code: d for d in checked(data)["diagnostics"]}
    assert found["W-PHASE-FIELD-COST"].acknowledged == "a planned long run"


def test_s5_a_small_mesh_gives_the_cost_information_and_no_cost_warning():
    out = checked(small())
    codes_ = [d.code for d in out["diagnostics"]]
    assert "I-PHASE-FIELD-COST" in codes_ and "W-PHASE-FIELD-COST" not in codes_
    assert out["cost"]["linear_solver"] == "direct"


def test_s5_the_saved_size_warns_above_a_quarter_and_refuses_above_maximum_saved_bytes(monkeypatch):
    no_engine(monkeypatch)
    data = small(factors=[0.1 * k for k in range(1, 11)], save_history="all")
    saved = checked(data)["storage"]["saved_bytes"]
    entry(data)["maximum_saved_bytes"] = 2 * saved
    found = {d.code: d.path for d in checked(data)["diagnostics"]}
    assert found["W-PHASE-FIELD-STORAGE"] == found["I-PHASE-FIELD-STORAGE"] == "physics.crack.save_history"
    entry(data)["maximum_saved_bytes"] = saved - 1
    exc = refused(data, run_it=True)
    assert codes(exc) == [("E-PHASE-FIELD-STORAGE", "physics.crack.save_history")]
    assert "maximum_saved_bytes" in str(exc) and "load_factors" in str(exc) and "mesh.element_size" in str(exc)
    # the same limit with save_history "none" (no per-step field) passes
    entry(data)["save_history"] = "none"
    out = checked(data)
    assert out["storage"]["saved_bytes"] < saved - 1 and "I-PHASE-FIELD-STORAGE" in {d.code for d in out["diagnostics"]}


def test_s5_the_engine_history_and_size_limits_refuse_before_the_solve(monkeypatch):
    no_engine(monkeypatch)
    data = small()
    monkeypatch.setattr(engine3d, "HISTORY_LIMIT_BYTES", 100)
    exc = refused(data, run_it=True)
    assert codes(exc) == [("E-PHASE-FIELD-STORAGE", "physics.crack.load_factors")] and "HISTORY_LIMIT_BYTES" in str(exc)
    monkeypatch.setattr(engine3d, "HISTORY_LIMIT_BYTES", 2 * 1024 ** 3)
    monkeypatch.setattr(engine3d, "MAX_FREE_DOFS", 100)
    assert codes(refused(data, run_it=True)) == [("E-DOMAIN", "mesh")]
    monkeypatch.setattr(engine3d, "MAX_FREE_DOFS", 300_000)
    monkeypatch.setattr(engine3d, "DIRECT_FORCED_LIMIT", 100)
    entry(data)["linear_solver"] = "direct"
    assert codes(refused(data, run_it=True)) == [("E-DOMAIN", "physics.crack.linear_solver")]


def test_s5_a_coarse_mesh_warns_and_one_with_no_fine_tetrahedron_is_refused():
    data = small()
    entry(data)["length_scale"] = "0.2 mm"
    found = [(d.code, d.path) for d in checked(data)["diagnostics"] if d.code == "W-RESOLUTION"]
    assert found == [("W-RESOLUTION", "mesh")]
    assert not [d for d in checked(small())["diagnostics"] if d.code == "W-RESOLUTION"]
    data = small()
    entry(data)["length_scale"] = "0.1 mm"
    assert codes(refused(data, run_it=True)) == [("E-DOMAIN", "physics.crack.length_scale")]


def once_per_run(category, steps, factors, text):
    """A warning of the engine's once-per-run form: the steps and their load factors as lists."""
    warning = category(f"load factors {factors}: {text}")
    warning.step_indices, warning.load_factors = list(steps), list(factors)
    return warning


def test_s5_every_engine_warning_becomes_a_diagnostic_once_per_code_and_step(monkeypatch):
    from galerkin.phase_field_fracture3d import (PhaseFieldLoadStepWarning, PhaseFieldResolutionWarning,
                                                 PhaseFieldStrengthWarning)
    real = kind.engine()

    def warns(mesh, **arguments):
        # the resolution warning in both forms: per step (its text starts with the load factor) and once per run
        # (step_indices); the same step twice gives one diagnostic
        for _ in range(2):
            warnings.warn("load factor 0.5: 3 damaged tetrahedra longer than 0.5 length_scale",
                          PhaseFieldResolutionWarning)
        warnings.warn(once_per_run(PhaseFieldResolutionWarning, [0, 1], [0.5, 1.0],
                                   "3 damaged tetrahedra longer than 0.5 length_scale"))
        warnings.warn(once_per_run(PhaseFieldLoadStepWarning, [1], [1.0], "the crack grew by about 9 l^2"))
        warnings.warn("load factor 1: the mean largest principal stress ... strength may govern",
                      PhaseFieldStrengthWarning)
        warnings.warn("length_scale 0.001 m is 0.5 times the body", UserWarning)
        warnings.warn("poisson_ratio 0.495 is above 0.49: P1 tetrahedra lock", UserWarning)
        warnings.warn("something else", RuntimeWarning)
        return real(mesh, **arguments)
    monkeypatch.setattr(kind, "engine", lambda: warns)
    result = run(Document.from_dict(small(factors=(0.5, 1.0))), verbose=False)
    found = [(d.code, d.path, d.message[:12]) for d in result.doc.diagnostics if d.code.startswith("W-")]
    assert found == [("W-RESOLUTION", "physics.crack.load_factors", "load step 0:"),
                     ("W-RESOLUTION", "physics.crack.load_factors", "load step 1:"),
                     ("W-LOAD-STEP", "physics.crack.load_factors", "at load step"),
                     ("W-STRENGTH", "physics.crack.length_scale", "load step 1:"),
                     ("W-LENGTH-SCALE", "physics.crack.length_scale", "the engine w"),
                     ("W-POISSON", "materials.glass.poisson_ratio", "the engine w"),
                     ("W-PHASE-FIELD-ENGINE", "physics.crack", "RuntimeWarni")], found


@pytest.mark.slow
def test_s5_a_real_near_incompressible_material_warns_at_its_poisson_ratio():
    data = small()
    data["materials"]["glass"]["poisson_ratio"] = 0.495
    result = run(Document.from_dict(data), verbose=False)
    assert ("W-POISSON", "materials.glass.poisson_ratio") in diagnostics(result)


@pytest.mark.slow
def test_s5_a_path_that_stops_keeps_its_converged_steps(tmp_path):
    data = small(factors=(0.5, 1.0, 40.0), staggered_iteration_limit=20)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    exc = err.value
    assert (exc.code, exc.path) == ("E-PATH-STOPPED", "physics.crack.load_factors")
    assert "step 2" in str(exc) and kind.ADVICE in str(exc) and kind.SOLVER_ADVICE not in str(exc)
    partial = exc.partial
    assert not partial.complete and list(partial.solid.load_factor) == [0.5, 1.0]
    whole = run(Document.from_dict(small(factors=(0.5, 1.0))), verbose=False)
    for key in ("displacement_history", "damage_history", "reaction_force_history"):
        assert digest(getattr(partial.solid, key)) == digest(getattr(whole.solid, key)), key
    stopped = partial.summary()["stopped"]
    assert stopped["at_load_factor"]["value"] == 1.0 and stopped["target"]["value"] == 40.0
    partial.save(tmp_path / "partial")
    assert (tmp_path / "partial" / "fields.npz").is_file()
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(small(staggered_iteration_limit=1)), verbose=False)
    assert (err.value.code, getattr(err.value, "partial", None)) == ("E-PATH-STOPPED", None)
    assert "nothing is kept" in str(err.value)


@pytest.mark.parametrize("message,advice", [("the damage active set cycles", kind.SOLVER_ADVICE),
                                            ("the body separated under the traction", kind.SEPARATION_ADVICE)])
def test_s5_a_step_that_fails_inside_the_solve_gets_its_advice(monkeypatch, message, advice):
    from galerkin.phase_field_fracture2d import PhaseFieldConvergenceError

    def fails(mesh, **arguments):
        n = len(mesh.nodes)
        raise PhaseFieldConvergenceError(f"load step 0 (factor 0.5): {message}", step_index=0, load_factor=0.0,
                                         displacement=np.zeros((n, 3)), damage=np.zeros(n),
                                         iterate_damage=np.zeros(n))
    monkeypatch.setattr(kind, "engine", lambda: fails)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(small()), verbose=False)
    assert err.value.code == "E-PATH-STOPPED" and advice in str(err.value) and kind.ADVICE not in str(err.value)


def block(split):
    """A 0.5 mm cube held in its normal direction on all six faces, its top pushed down 2 um: every principal strain
    is a compression."""
    data = bar("AT2", [1.0], split=split, supports={"left": "roller", "right": "roller", "bottom": "roller",
                                                   "z0": "roller", "z1": "roller"},
               prescribed_displacement={"top": {"y": "-2 um"}})
    comp = data["geometry"]["components"]["bar"]
    comp["domain"] = {"xmin": 0, "xmax": 0.5, "ymin": 0, "ymax": 0.5, "zmin": 0, "zmax": 0.5}
    comp["features"][0]["layers"][0]["thickness"] = 0.5
    data["materials"]["glass"]["poisson_ratio"] = 0.2
    return data


@pytest.mark.parametrize("split,undamaged", [("spectral", True), ("none", False)])
def test_s5_a_confined_compressed_body_with_the_spectral_split_stays_intact(split, undamaged):
    result = run(Document.from_dict(block(split)), verbose=False)
    if undamaged:
        assert result.damage.max() <= 1e-20, result.damage.max()
    else:
        assert result.damage.min() >= 1e-6, result.damage.min()


# ------------------------------------------------------------------------------------------------ S6

def saved_files(result, data, tmp_path):
    """S6: the saved files, the result format and the unit of every saved field of a run of ``data``."""
    out = result.save(tmp_path / "run")
    assert sorted(p.name for p in Path(out).iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((Path(out) / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "mechanics.phase_field_fracture3d-result-v1"
    assert summary["complete"] is True and len(summary["steps"]) == 2
    with np.load(Path(out) / "fields.npz", allow_pickle=False) as f:
        assert str(f["result_format"]) == summary["result_format"]
        assert str(f["field_layout"]) == summary["field_layout"]
        names = set(f.files) - {"result_format", "field_layout", "metadata_json"}
        assert names == set(kind.FIELDS) - {"displacement_history"}
        for name in names:
            quantity = kind.FIELDS[name][0]
            if quantity is not None:
                assert summary["field_units"][name] == units.quantity(quantity).unit, name
    with pytest.raises(OSError):
        result.save(tmp_path / "run")
    assert json.loads((Path(out) / "model.json").read_text(encoding="utf-8")) == data
    log = (Path(out) / "log.txt").read_text(encoding="utf-8")
    assert "estimated before the solve" in log and "measured:" in log


@pytest.mark.slow
def test_s6_saved_files_result_format_and_field_units(shipped, tmp_path):
    saved_files(shipped, example(), tmp_path)


def test_s6_on_the_coarser_mesh_saved_files_result_format_and_field_units(coarse, tmp_path):
    saved_files(coarse, coarse_document(), tmp_path)


def reactions_sum_to_the_engines(result):
    """S6: the per-step reactions by boundary sum to the engine's, and the summary's steps hold the engine's numbers."""
    total = np.asarray(result.solid.reaction_force_history).sum(axis=1)
    by_name = result.reaction_by_boundary()
    assert set(by_name) == {"bottom", "z0", "z1", "top"}
    scale = max(np.abs(v).max() for v in by_name.values())
    assert np.abs(sum(by_name.values()) - total).max() <= 1e-12 * scale
    steps = result.summary()["steps"]
    for k, step in enumerate(steps):
        assert step["reaction_force"]["top"]["values"] == list(by_name["top"][k])
        assert step["strain_energy"]["value"] == result.solid.strain_energy[k]
        assert step["fracture_energy"]["value"] == result.solid.fracture_energy[k]
        assert step["staggered_iterations"] == int(result.solid.staggered_iterations[k])
        assert step["linear_solver"] == "direct"


@pytest.mark.slow
def test_s6_the_reactions_by_boundary_sum_to_the_engines(shipped):
    reactions_sum_to_the_engines(shipped)


def test_s6_on_the_coarser_mesh_the_reactions_by_boundary_sum_to_the_engines(coarse):
    reactions_sum_to_the_engines(coarse)


def uncompressed(path):
    with zipfile.ZipFile(path) as z:
        return sum(i.file_size for i in z.infolist())


@pytest.mark.slow
@pytest.mark.parametrize("history", ["damage", "all", "none"])
def test_s6_the_saved_size_is_the_estimate_for_each_save_history(history, tmp_path):
    factors = [0.05 * k for k in range(1, 13)]
    result = run(Document.from_dict(small(factors=factors, save_history=history)), verbose=False)
    out = result.save(tmp_path / history)
    size = uncompressed(Path(out) / "fields.npz")
    estimate = result.storage["saved_bytes"]
    assert result.storage["steps"] == 12 and result.storage["save_history"] == history
    assert abs(size - estimate) <= 0.01 * size + 64_000, (history, size, estimate)
    assert result.storage["engine_history_bytes"] == 12 * int(result.mesh.num_nodes) * 7 * 8


def cost_rests_on_the_runs_counts(result):
    """S6: the counts the cost estimate rests on are the run's own, which hold on any machine: the tetrahedra, the
    free displacement unknowns (3 N less the components the test's own supports hold: the bottom in x, y and z, both
    z faces in z, the top in y), the displacement solver the engine took, the table's time at those counts, and the
    steps below a crack's onset taking no more staggered iterations than the estimate gives such a step. The measured
    time per iteration against the estimate (registered: within a factor 3) depends on the machine and is printed as
    a recorded measurement, not asserted."""
    mesh, cost, solid = result.mesh, result.cost, result.solid
    b = mesh.boundary
    held = {(int(n), c) for n in b["bottom"] for c in range(3)} | {(int(n), 2) for n in [*b["z0"], *b["z1"]]}
    held |= {(int(n), 1) for n in b["top"]}
    assert cost["tetrahedra"] == int(mesh.num_tets)
    assert cost["free_unknowns"] == 3 * int(mesh.num_nodes) - len(held)
    assert cost["linear_solver"] == solid.linear_solver == "direct"
    split = result.solver_arguments["split"]
    assert cost["seconds_per_iteration"] == kind.seconds_per_iteration(int(mesh.num_tets), split, "direct")
    assert cost["below_onset_seconds"] == kind.BELOW_ONSET_ITERATIONS * cost["seconds_per_iteration"]
    assert 1 <= int(np.max(solid.staggered_iterations)) <= kind.BELOW_ONSET_ITERATIONS, solid.staggered_iterations
    print(f"S6 cost (recorded, not asserted): {int(mesh.num_tets)} tetrahedra, estimated "
          f"{cost['seconds_per_iteration']:.3g} s, measured {result.seconds_per_iteration:.3g} s per staggered "
          f"iteration, {result.seconds_per_iteration / cost['seconds_per_iteration']:.2f} times")


@pytest.mark.slow
def test_s6_the_cost_estimate_rests_on_the_runs_own_counts(shipped):
    cost_rests_on_the_runs_counts(shipped)


def test_s6_on_the_coarser_mesh_the_cost_estimate_rests_on_the_runs_own_counts(coarse):
    cost_rests_on_the_runs_counts(coarse)


def test_s6_the_estimates_follow_the_engine_page_table():
    # the table's own points come back; between them the log-log line
    assert kind.seconds_per_iteration(48_000, "none", "direct") == pytest.approx(10.1, rel=1e-12)
    assert kind.seconds_per_iteration(196_608, "none", "direct") == pytest.approx(178.8, rel=1e-12)
    assert kind.seconds_per_iteration(196_608, "none", "amg-cg") == pytest.approx(19.0, rel=1e-12)
    assert kind.seconds_per_iteration(511_104, "none", "amg-cg") == pytest.approx(120.0, rel=1e-12)
    assert kind.seconds_per_iteration(196_608, "spectral", "amg-cg") == pytest.approx(30.2, rel=1e-12)
    cost = kind.estimate_cost(48_000, 27_000, "none", "direct", history_bytes=10 ** 9)
    assert cost["memory_gb"] == pytest.approx(0.8 + 1.0, rel=1e-12)
    cost = kind.estimate_cost(196_608, 100_000, "none", "amg-cg")
    assert cost["memory_gb"] == pytest.approx(2.1, rel=1e-12)
    storage = kind.estimate_storage(1000, 4000, 7, "damage")
    by = storage["saved_bytes_by_history"]
    assert by["damage"] - by["none"] == 7 * 8 * 1000 and by["all"] - by["none"] == 7 * 32 * 1000
    assert storage["engine_history_bytes"] == 7 * 1000 * 7 * 8


# ------------------------------------------------------------------------------------------------ the review: K1, K2

def pressed_block(split):
    """K1: the engine page's pressed edge crack on the smallest mesh that shows it: a block 1 x 1 x 0.25 mm on cells of
    0.25 mm (192 tetrahedra), l = 1 mm, AT1, an edge crack of 0.5 mm across y = 0.5 mm (held to 0.5 mm less the hold
    radius, 0.35 mm), the bottom clamped and the top pressed 100 nm in one step."""
    corners = ((0, 0), (0.5, 0), (0.5, 0.25), (0, 0.25))
    physics = {"type": "mechanics.phase_field_fracture3d", "crack_density": "AT1", "split": split,
               "length_scale": "1 mm", "supports": {"bottom": "fixed"},
               "prescribed_displacement": {"top": {"y": "-100 nm"}},
               "initial_cracks": [{"polygon": [[f"{x} mm", "0.5 mm", f"{z} mm"] for x, z in corners]}],
               "load_factors": {"values": [1.0]}}
    return {"openphysics": "0.3", "name": "pressed block",
            "geometry": {"version": 1, "components": {"block": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.25},
                "background": {"material": None},
                "features": [{"name": "block", "type": "layers", "z0": 0,
                              "layers": [{"name": "glass", "thickness": 0.25, "material": "glass"}]}]}}},
            "materials": {"glass": {"youngs_modulus": "70 GPa", "poisson_ratio": NU,
                                    "critical_energy_release_rate": "8 N/m"}},
            "physics": {"block": physics}, "mesh": {"element_size": "0.25 mm"}}


def engine_codes(*docs):
    """The codes of every warning the run's documents hold that only an uncoded engine warning would give."""
    return [d.code for doc in docs for d in doc.diagnostics if d.code in ("W-ENGINE", "W-PHASE-FIELD-ENGINE")]


def test_k1_a_pressed_block_with_no_split_warns_that_the_crack_closes():
    """K1: the engine's PhaseFieldCrackClosureWarning becomes one W-CRACK-CLOSING at the split, not a W-ENGINE of the
    generic collector; the spectral split, which keeps the contact, gives none."""
    doc = Document.from_dict(pressed_block("none"))
    result = run(doc, verbose=False)
    assert result.mesh.num_tets == 192
    closing = [d for d in result.doc.diagnostics if d.code == "W-CRACK-CLOSING"]
    assert [d.path for d in closing] == ["physics.block.split"], diagnostics(result)
    assert "load steps [0]" in closing[0].message and "pressed shut" in closing[0].message
    assert not engine_codes(doc, result.doc) and "W-BAND-LOCKING" not in {c for c, _ in diagnostics(result)}
    spectral = run(Document.from_dict(pressed_block("spectral")), verbose=False)
    assert not {"W-CRACK-CLOSING", "W-ENGINE", "W-PHASE-FIELD-ENGINE"} & {c for c, _ in diagnostics(spectral)}


def test_k1_closing_locking_and_load_step_come_once_per_run_also_when_the_path_stops(monkeypatch):
    """K1: the once-per-run warnings of a run that stops at its second step and of its converged part run again are
    one W-CRACK-CLOSING and one W-BAND-LOCKING at the split and one W-LOAD-STEP at the load factors, with the steps of
    both runs; none comes again as W-ENGINE."""
    from galerkin.phase_field_fracture2d import PhaseFieldConvergenceError
    from galerkin.phase_field_fracture3d import (PhaseFieldBandLockingWarning, PhaseFieldCrackClosureWarning,
                                                 PhaseFieldLoadStepWarning)
    real = kind.engine()

    def stops(mesh, **arguments):
        factors = list(arguments["load_factors"])
        warnings.warn(once_per_run(PhaseFieldCrackClosureWarning, [0], factors[:1], "the broken band is pressed shut"))
        warnings.warn(once_per_run(PhaseFieldBandLockingWarning, [0], factors[:1], "the broken band carries shear"))
        warnings.warn(once_per_run(PhaseFieldLoadStepWarning, [len(factors) - 1], factors[-1:], "the crack grew"))
        if len(factors) == 2:
            n = len(mesh.nodes)
            raise PhaseFieldConvergenceError("load step 1 (factor 1): the staggered iteration limit", step_index=1,
                                             load_factor=0.5, displacement=np.zeros((n, 3)), damage=np.zeros(n),
                                             iterate_damage=np.zeros(n))
        return real(mesh, **arguments)
    monkeypatch.setattr(kind, "engine", lambda: stops)
    data = pressed_block("none")
    entry(data)["load_factors"] = {"values": [0.5, 1.0]}
    doc = Document.from_dict(data)
    with pytest.raises(DocumentError) as err:
        run(doc, verbose=False)
    assert err.value.code == "E-PATH-STOPPED"
    held = err.value.partial.doc
    found = [(d.code, d.path) for d in held.diagnostics if d.code in ("W-CRACK-CLOSING", "W-BAND-LOCKING",
                                                                      "W-LOAD-STEP")]
    assert sorted(found) == [("W-BAND-LOCKING", "physics.block.split"), ("W-CRACK-CLOSING", "physics.block.split"),
                             ("W-LOAD-STEP", "physics.block.load_factors")], found
    load_step = next(d for d in held.diagnostics if d.code == "W-LOAD-STEP")
    assert "load steps [0, 1]" in load_step.message
    assert not engine_codes(doc, held)


#: K2: every warning code this kind gives after the check before the solve
RUN_WARNINGS = ("W-RESOLUTION", "W-LENGTH-SCALE", "W-LOAD-STEP", "W-CRACK-CLOSING", "W-BAND-LOCKING", "W-STRENGTH",
                "W-POISSON", "W-PHASE-FIELD-ENGINE", "W-PHASE-FIELD-STORAGE", "W-PHASE-FIELD-COST")


def test_k2_the_run_warnings_of_this_kind_fail_strict():
    from physmat.units import Diagnostic
    from simcase.cli import _late_exit
    for code in RUN_WARNINGS:
        assert _late_exit([Diagnostic(code, "physics.block", "a run warning")], True) == 3, code


def test_k2_accept_acknowledges_the_run_warnings_for_strict(monkeypatch, tmp_path):
    """K2: simcase run --strict refuses the pressed block with every engine warning class this kind maps (the real
    W-LENGTH-SCALE and W-CRACK-CLOSING, the others added by the engine's own classes) and W-PHASE-FIELD-STORAGE; the
    same run passes with accept for those codes, W-PHASE-FIELD-ENGINE naming its warning by its text."""
    from galerkin.phase_field_fracture3d import (PhaseFieldBandLockingWarning, PhaseFieldLoadStepWarning,
                                                 PhaseFieldResolutionWarning, PhaseFieldStrengthWarning)
    from simcase.cli import main
    real = kind.engine()

    def warns(mesh, **arguments):
        warnings.warn(once_per_run(PhaseFieldResolutionWarning, [0], [1.0], "3 damaged tetrahedra longer than 0.5 l"))
        warnings.warn(once_per_run(PhaseFieldLoadStepWarning, [0], [1.0], "the crack grew by about 9 l^2"))
        warnings.warn(once_per_run(PhaseFieldBandLockingWarning, [0], [1.0], "the broken band carries shear"))
        warnings.warn("load factor 1: the mean largest principal stress ... strength may govern",
                      PhaseFieldStrengthWarning)
        warnings.warn("poisson_ratio 0.495 is above 0.49: P1 tetrahedra lock", UserWarning)
        warnings.warn("an uncoded note of the engine", RuntimeWarning)
        return real(mesh, **arguments)
    monkeypatch.setattr(kind, "engine", lambda: warns)
    data = pressed_block("none")
    (component,) = data["geometry"]["components"].values()
    component["accept"] = {"W-TOP-IS-A-SIDE": "the block is pressed on its y = ymax side"}
    entry(data)["maximum_saved_bytes"] = 2 * checked(data)["storage"]["saved_bytes"]
    path = tmp_path / "plain.json"
    path.write_text(json.dumps(data))
    assert main(["run", str(path), "-o", str(tmp_path / "plain"), "--strict", "--quiet"]) == 3
    raised = {d.code for d in run(Document.from_dict(data), verbose=False).doc.diagnostics
              if d.severity == "warning" and d.acknowledged is None}
    assert raised == set(RUN_WARNINGS) - {"W-PHASE-FIELD-COST"}, raised
    entry(data)["accept"] = {code: "a reviewed run" for code in raised - {"W-PHASE-FIELD-ENGINE"}}
    entry(data)["accept"]["W-PHASE-FIELD-ENGINE"] = {"an uncoded note of the engine": "a reviewed note"}
    doc = Document.from_dict(data)
    result = run(doc, verbose=False)
    found = [d for d in result.doc.diagnostics if d.code in raised]
    assert {d.code for d in found} == raised and all(d.acknowledged for d in found), [
        (d.code, d.acknowledged) for d in found]
    path = tmp_path / "accepted.json"
    path.write_text(json.dumps(data))
    assert main(["run", str(path), "-o", str(tmp_path / "accepted"), "--strict", "--quiet"]) == 0


# ------------------------------------------------------------------------------------------------ the review: A

def held_as_large_as_written(nodes, held, r, moved, mesh):
    front = float(nodes[held, 0].max())
    assert front <= A * (1 + 1e-12) and front >= A - r, (front, r)
    assert float(nodes[held, 0].min()) == 0.0 and {0.0, T} <= set(np.round(nodes[held, 2], 15))
    assert moved == 1 and r == pytest.approx(longest(mesh), rel=0.5)


@pytest.mark.slow
def test_a_the_initial_crack_is_held_as_large_as_written(shipped):
    """Review A: the hold reaches r past the polygon, so the edge inside the body (x = 0.3 mm) is moved in by r; the
    edges on the body's boundary (x = 0 and the two faces) stay. No held node lies past the written front, the hold
    reaches it, and the summary reports one edge moved."""
    (crack,) = shipped.summary()["initial_cracks"]
    held_as_large_as_written(np.asarray(shipped.mesh.nodes), shipped.held_nodes(), crack["hold_radius"]["value"],
                             crack["inner_edges_moved"], shipped.mesh)


def test_a_on_the_shipped_mesh_no_held_node_lies_past_the_written_front():
    """Review A on the shipped example's own mesh, without the solve: the same checks on the hold the document's run
    takes (``crack_hold``; the slow test above reads the same hold back from the solved example)."""
    data = example()
    mesh = kind.fracture3d_mesh(data)
    hold, (crack,) = kind.crack_hold(Document.from_dict(data), mesh)
    held = np.array(sorted(hold), dtype=np.int64)
    held_as_large_as_written(np.asarray(mesh.nodes), held, crack["hold_radius"], crack["inner_edges_moved"], mesh)


def test_a_a_crack_written_in_two_pieces_holds_like_one():
    """Review A: the edge where two pieces meet (x = 0.15 mm) lies on the other piece, a joint, and is not moved."""
    data = example()
    whole = kind.crack_hold(Document.from_dict(data), kind.fracture3d_mesh(data))
    entry(data)["initial_cracks"] = [polygon((0, 0, 0), (0.15, 0, 0), (0.15, 0, 0.1), (0, 0, 0.1)),
                                     polygon((0.15, 0, 0), (0.3, 0, 0), (0.3, 0, 0.1), (0.15, 0, 0.1))]
    pieces = kind.crack_hold(Document.from_dict(data), kind.fracture3d_mesh(data))
    assert pieces[0] == whole[0]
    assert [c["inner_edges_moved"] for c in pieces[1]] == [0, 1]


def test_a_a_crack_too_small_for_its_hold_radius_is_refused_by_the_size_it_needs(monkeypatch):
    """Review A: a crack 0.05 mm long on the example's 0.07 mm mesh (r = 0.080 mm) has no area left, and the refusal
    names the size it needs."""
    no_engine(monkeypatch)
    data = example()
    entry(data)["initial_cracks"] = [polygon((0, 0, 0), (0.05, 0, 0), (0.05, 0, 0.1), (0, 0, 0.1))]
    exc = refused(data, run_it=True)
    assert codes(exc) == [("E-DOMAIN", "physics.crack.initial_cracks[0]")]
    # r is the longest edge of the tetrahedra the crack crosses, so its last digits are the mesh's: 8.00391e-05 m on
    # Linux, another value on macOS, whose Qhull (fused multiply-adds) meshes otherwise
    import re
    r = float(re.search(r"moved in by its hold radius r = (\S+) m", str(exc)).group(1))
    assert f"{r * 1e3:.2f}" == "0.08"
    across = float(re.search(r"more than (\S+) m across", str(exc)).group(1))
    assert f"more than {r:.6g} m in" in str(exc) and abs(across - 2 * r) <= 1e-5 * across    # both printed to 6 digits


def front_reaction(size):
    """The example with split "none", the top raised 2 nm in one step, on a uniform mesh of ``size`` mm: the top
    reaction in mN."""
    data = example()
    entry(data)["split"] = "none"
    entry(data)["prescribed_displacement"]["top"]["y"] = "2 nm"
    entry(data)["load_factors"] = {"values": [1.0]}
    data["mesh"] = {"element_size": f"{size} mm"}
    result = run(Document.from_dict(data), verbose=False)
    return float(result.reaction_by_boundary()["top"][-1][1]) * 1e3


@pytest.mark.slow
def test_a_the_reaction_of_the_held_crack_agrees_on_two_meshes():
    """Review A, registered after the reviewer's measurement (post hoc): the top reaction on the 0.09 mm and the
    shipped 0.07 mm mesh within 2 %. Before the repair the band reached past the front (to 0.375 and 0.344 mm) and
    the reactions were 4.15 and 4.37 mN, 5 % apart."""
    wide, fine = front_reaction(0.09), front_reaction(0.07)
    print(f"A: top reaction {wide:.4g} mN (0.09 mm), {fine:.4g} mN (0.07 mm)")
    assert abs(wide - fine) <= 0.02 * fine, (wide, fine)
