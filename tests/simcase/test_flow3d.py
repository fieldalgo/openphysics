# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.stokes3d`` and ``flow.navier_stokes3d``: steady flow in a 3d component.

The physics of the solve is galerkin's (``tests/galerkin/test_stokes3d*.py``, ``test_navier_stokes3d*.py``); these are
checks of the document route. Registered before the implementation, never loosened:

- F1: the shipped duct documents run through ``run`` give the velocity, pressure, edges, flow rates, wall shear and
  dissipation (and the Navier–Stokes residuals), bit for bit (SHA-256), of a direct galerkin call on the mesh ``run``
  solved on with the run's keyword arguments.
- F2: closed forms the P2-P1 pair holds exactly and in which convection vanishes, for both types: Couette with end
  tractions (1e-9 of U and of mu U/H), a hydrostatic box with a stress-free top (1e-9 of rho g H and of
  rho g H^2/mu), rigid translation on every face (1e-10 of |U|; pressure 1e-9 of mu |U|/H).
- F3: Stokes flow in a square duct (side a = 1 mm, plug inlet, stress-free outlet): the developed pressure gradient,
  the least-squares slope dp/dz over the vertices with 2 mm <= z <= 4 mm, against the series solution
  G* = -mu U a^2 / (k a^4): within 2e-2 at h = 0.25 mm and 1e-2 at h = 0.125 mm (smaller), and the outlet carries the
  inlet flow U a^2 to 1e-9.
- F4: the Navier–Stokes duct at Re = rho U a / mu = 10 (L = 8 mm, window 3 mm <= z <= 6 mm): the same reference
  within 2e-2 at h = 0.25 mm, the iteration converged. The developed region is convection-free: F4 checks the
  developed limit, the entry flow only through F1.
- D1-D7 (registered 2026-12-23, before the implementation): the solved inlet flow is v A within 1e-12, duct corners
  and a round rim included (D1), in every order of the names (D2); the developed gradient of the duct at 0.25 mm within
  2e-2 of the series solution and within 1e-3 between the orders (D3); a lid, a rigid translation (D4) and an inlet
  written first (D5) unchanged bit for bit; a factor above 1.5 not applied, with a warning (D6); SHA-256 against a direct
  call with the test's own values (D7).
- F5: refusals by code and path, the engine not called.
- F6: save writes summary.json, model.json, log.txt, fields.npz and refuses a second save.

Tiers: F3 at h = 0.125 mm (165,700 unknowns; its sparse LU needed more than 11 GiB and was stopped for lack of
memory on a 16 GiB machine, 2026-12-16, so it is not yet judged), F4 and F1 on the shipped Navier–Stokes duct run in
the slow tier. Post hoc (not registered, labelled where they stand): F1 on a coarse Navier–Stokes duct for the
pull-request tier; the corner split's count and volume in the rigid-translation case.
"""

import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

import galerkin.navier_stokes3d
import galerkin.stokes3d
from galerkin import QuadraticMesh3D
from simcase import Document, DocumentError, run
from simcase import flow3d
from simcase.diagnostics import DiagnosticList

MU = 1e-3            # Pa s
RHO = 1000.0         # kg/m^3
EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
ZERO = ["0 m/s", "0 m/s", "0 m/s"]


def shipped(name, save_fields=False):
    doc = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    doc["results"]["save_fields"] = save_fields
    return doc


def box(kind, size, pv, *, lengths=(1, 1, 1), traction=None, body=None):
    """A box [0, Lx] x [0, Ly] x [0, Lz] mm on the extrude route (sides left/right x, bottom/top y, z0/z1 z)."""
    lx, ly, lz = lengths
    p = {"type": kind, "prescribed_velocity": pv}
    if traction:
        p["traction"] = traction
    if body is not None:
        p["body_force_density"] = body
    water = {"dynamic_viscosity": f"{MU!r} Pa s"}
    if kind == flow3d.NAVIER_STOKES:
        water["mass_density"] = f"{RHO!r} kg/m^3"
    return {"openphysics": "0.3", "name": "box",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": lx, "ymin": 0, "ymax": ly, "zmin": 0, "zmax": lz},
                "background": {"material": None},
                "features": [{"name": "fluid", "type": "layers", "z0": 0,
                              "layers": [{"name": "fluid", "thickness": lz, "material": "water"}]}]}}},
            "materials": {"water": water}, "physics": {"f": p}, "mesh": {"element_size": size},
            "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def solve(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def sha(a):
    a = np.ascontiguousarray(np.asarray(a))
    return hashlib.sha256(a.dtype.str.encode() + str(a.shape).encode() + a.tobytes()).hexdigest()


def vertices(r):
    return r.node_coordinates


def p2_points(r):
    return QuadraticMesh3D(r.mesh).nodes


BOTH = [flow3d.STOKES, flow3d.NAVIER_STOKES]


# ----------------------------------------------------------------------------- F1

@pytest.mark.parametrize("name", ["flow_duct_stokes3d",
                                  pytest.param("flow_duct_navier_stokes3d", marks=pytest.mark.slow)])
def test_f1_run_equals_a_direct_galerkin_call(name):
    r = solve(shipped(name))
    q = QuadraticMesh3D(r.mesh)
    if r.physics_type == flow3d.NAVIER_STOKES:
        direct = galerkin.navier_stokes3d.solve_navier_stokes_3d(q, **r.solver_arguments)
        assert direct.newton_residuals == r.solved.newton_residuals
        assert direct.iteration_count == r.solved.iteration_count
    else:
        direct = galerkin.stokes3d.solve_stokes_3d(q, **r.solver_arguments)
    for field in ("velocity", "pressure", "edges"):
        assert sha(getattr(direct, field)) == sha(getattr(r.solved, field)), field
    assert sha(direct.velocity) == sha(r.velocity)
    assert list(direct.volumetric_flow_rate) == list(r.solved.volumetric_flow_rate)
    for tag in direct.volumetric_flow_rate:
        assert sha(direct.volumetric_flow_rate[tag]) == sha(r.solved.volumetric_flow_rate[tag])
        assert sha(direct.wall_shear_stress[tag]) == sha(r.solved.wall_shear_stress[tag])
    assert sha(direct.viscous_dissipation) == sha(r.solved.viscous_dissipation)
    # the arguments are the document's: viscosity per region, the inlet first and the walls with the inlet's edges
    kw = r.solver_arguments
    assert kw["dynamic_viscosity"] == {"water": MU}
    assert kw["prescribed_velocity"]["z0"] == (0.0, 0.0, 1e-3 if r.physics_type == flow3d.STOKES else 1e-2)
    assert kw["traction"] == {"z1": (0.0, 0.0, 0.0)}
    assert all(callable(kw["prescribed_velocity"][w]) for w in ("left", "right", "bottom", "top"))


def test_post_hoc_small_navier_stokes_duct_equals_a_direct_galerkin_call():
    # post hoc (not registered): F1's Navier–Stokes check on a coarse duct, for the pull-request tier (the shipped
    # Navier–Stokes duct takes about 90 s and runs in the slow tier)
    walls = {k: ZERO for k in ("left", "right", "bottom", "top")}
    doc = box(flow3d.NAVIER_STOKES, "0.5 mm", {"z0": ["0 m/s", "0 m/s", "10 mm/s"], **walls}, lengths=(1, 1, 3),
              traction={"z1": ["0 Pa", "0 Pa", "0 Pa"]})
    r = solve(doc)
    assert r.solved.iteration_count >= 1
    direct = galerkin.navier_stokes3d.solve_navier_stokes_3d(QuadraticMesh3D(r.mesh), **r.solver_arguments)
    assert direct.newton_residuals == r.solved.newton_residuals
    for field in ("velocity", "pressure", "edges"):
        assert sha(getattr(direct, field)) == sha(getattr(r.solved, field)), field


# ----------------------------------------------------------------------------- the prescribed flow rate

def _flow_warnings(r):
    return [d for d in r.doc.diagnostics if d.code == "W-PRESCRIBED-FLOW"]


INLET, WALLS = {"z0": ["0 m/s", "0 m/s", "1 mm/s"]}, {k: ZERO for k in ("left", "right", "bottom", "top")}
SIDES = list(WALLS.items())
ORDERS = {"inlet first": {**INLET, **WALLS}, "walls first": {**WALLS, **INLET},
          "between": {**dict(SIDES[:2]), **INLET, **dict(SIDES[2:])}}


def ordered_duct(order, size="0.5 mm", kind=flow3d.STOKES, length=2):
    return box(kind, size, dict(ORDERS[order]), lengths=(1, 1, length))


def own_factor(r, inlet="z0"):
    """This test's factor on the inlet's velocity, written apart from simcase's: total area over the area the edge
    midpoints off the walls stand for (each a third of its face)."""
    x = np.asarray(r.mesh.nodes)
    held = {tuple(np.round((x[f[i]] + x[f[k]]) / 2, 12)) for t in WALLS for f in np.asarray(r.mesh.tagged_faces[t])
            for i, k in ((0, 1), (1, 2), (2, 0))}
    total = free = 0.0
    for f in np.asarray(r.mesh.tagged_faces[inlet]):
        a, b, c = x[f]
        area = 0.5 * np.linalg.norm(np.cross(b - a, c - a))
        total += area
        free += area / 3 * sum(tuple(np.round(m, 12)) not in held for m in ((a + b) / 2, (b + c) / 2, (c + a) / 2))
    return total / free


@pytest.mark.parametrize("kind, size", [(flow3d.STOKES, "0.5 mm"), (flow3d.STOKES, "0.333333 mm"),
                                        (flow3d.STOKES, "0.25 mm"), (flow3d.NAVIER_STOKES, "0.5 mm")])
def test_d1_d2_the_flow_is_the_prescribed_one_in_every_order(kind, size):
    for order in ORDERS:
        r = solve(ordered_duct(order, size, kind))
        flow = r.summary()["prescribed_flow"]
        assert set(flow) == {"z0"} and not _flow_warnings(r)
        assert flow["z0"]["requested"]["value"] == pytest.approx(-1e-9, rel=1e-12, abs=0), order
        assert flow["z0"]["actual"]["value"] == pytest.approx(-1e-9, rel=1e-12, abs=0), order
        assert (flow["z0"]["corrected_points"] == 0) == (order == "inlet first")


@pytest.mark.parametrize("size", ["0.5 mm", "0.333333 mm", "0.25 mm"])
def test_d1_d2_a_round_pipe(size):
    """The rim is curved: the requested flow is v times the area of the mesh's inlet."""
    pytest.importorskip("meshloom")
    import meshloom
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    pipe = box(flow3d.STOKES, size, {}, lengths=(1, 1, 2))
    component = pipe["geometry"]["components"]["c"]
    component["domain"].update(xmin=-1, ymin=-1)
    component["features"] = [{"name": "pipe", "id": "pipe", "type": "cylinder", "cx": 0, "cy": 0, "r": 0.5, "zmin": 0,
                              "zmax": 2, "material": "water"}]
    inlet, wall = {"pipe.bottom": INLET["z0"]}, {"pipe.side": ZERO}
    for velocity in ({**inlet, **wall}, {**wall, **inlet}):
        pipe["physics"]["f"]["prescribed_velocity"] = velocity
        r = solve(pipe)
        x = np.asarray(r.mesh.nodes)[np.asarray(r.mesh.tagged_faces[r.tag_of["pipe.bottom"]])]
        area = 0.5 * np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1).sum()
        flow = r.prescribed_flow["pipe.bottom"]
        assert flow["requested"] == pytest.approx(-1e-3 * area, rel=1e-12, abs=0)
        assert flow["actual"] == pytest.approx(-1e-3 * area, rel=1e-12, abs=0)
        # the wall's flat facets leak when the inlet moves its edge: 2.7 % at 0.5 mm, below 1 % on the finer meshes
        leak = abs(r.volumetric_flow_rate["pipe.side"] / flow["requested"])
        assert leak == 0.0 or next(iter(velocity)) == "pipe.bottom"
        assert [d.path for d in _flow_warnings(r)] == ["physics.f.prescribed_velocity.pipe.side"] * (leak > 0.01)


def test_d3_the_order_does_not_change_the_developed_flow():
    exact = MU * 1e-3 * 1e-6 / (0.0351443 * 1e-12)
    slopes = []
    for order in ("inlet first", "walls first"):
        r = solve(ordered_duct(order, "0.25 mm", length=5))
        z = vertices(r)[:, 2]
        inside = (z > 2e-3) & (z < 3.5e-3 + 1e-9)
        slopes.append(-np.polyfit(z[inside], r.pressure[inside], 1)[0])
    print("D3:", [s / exact - 1 for s in slopes], "between the orders:", slopes[1] / slopes[0] - 1)
    assert all(abs(s / exact - 1) <= 2e-2 for s in slopes)
    assert abs(slopes[1] / slopes[0] - 1) <= 1e-3


@pytest.mark.parametrize("order", list(ORDERS))
def test_a_leak_through_walls_is_warned_about(order):
    """An oblique inlet written before a wall moves that wall's edge across it; the inlet's own flow stays right."""
    doc = ordered_duct(order)
    doc["physics"]["f"]["prescribed_velocity"]["z0"] = ["1 mm/s", "0.5 mm/s", "1 mm/s"]
    r = solve(doc)
    assert r.prescribed_flow["z0"]["actual"] == pytest.approx(-1e-9, rel=1e-12, abs=0)
    leaking = {w for w in WALLS if abs(r.volumetric_flow_rate[w]) > 1e-2 * 1e-9}
    after = list(ORDERS[order])[list(ORDERS[order]).index("z0") + 1:]
    assert leaking == set(after)
    assert {d.path for d in _flow_warnings(r)} == {f"physics.f.prescribed_velocity.{w}" for w in leaking}
    assert all(f"Write {d.path.split('.')[-1]!r} first" in d.message for d in _flow_warnings(r))


def _old_values(q, prescribed):
    """The boundary values before the correction: a shared point keeps the first tag's value, and nothing else."""
    first = {}
    for tag, value in prescribed.items():
        for p in q.nodes[np.unique(q.tagged_faces[tag])].tolist():
            first.setdefault(tuple(p), value)
    return {tag: (lambda points: np.array([first[tuple(p)] for p in np.asarray(points).reshape(-1, 3).tolist()]))
            for tag in prescribed}


@pytest.mark.parametrize("case", ["lid", "rigid", "inlet first"])
def test_d4_d5_unchanged_bit_for_bit(case):
    lid = {**WALLS, "z0": ZERO, "z1": ["1 mm/s", "0 m/s", "0 m/s"]}
    velocity = {"lid": lid, "rigid": {k: ["1 mm/s", "2 mm/s", "3 mm/s"] for k in lid},
                "inlet first": ORDERS["inlet first"]}[case]
    r = solve(box(flow3d.STOKES, "0.25 mm" if case != "inlet first" else "0.5 mm", velocity))
    si = r.doc.si["physics"]["f"]["prescribed_velocity"]
    q = QuadraticMesh3D(r.mesh)
    old = _old_values(q, {r.tag_of[b]: tuple(map(float, v)) for b, v in si.items()})
    direct = galerkin.stokes3d.solve_stokes_3d(q, **{**r.solver_arguments, "prescribed_velocity": old})
    assert not r.corrected
    assert sha(direct.velocity) == sha(r.velocity) and sha(direct.pressure) == sha(r.pressure)


def test_d6_too_few_elements_are_left_as_written_and_warned_about():
    """One square across the duct: each inlet face has two edges on walls and keeps a third of its flow."""
    r = solve(ordered_duct("walls first", "2 mm"))
    flow = r.prescribed_flow["z0"]
    assert flow["corrected_points"] == 0 and flow["velocity_factor"] == 1.0 and own_factor(r) > 1.5
    assert flow["actual"] == pytest.approx(flow["requested"] / own_factor(r), rel=1e-12, abs=0)
    found, = _flow_warnings(r)
    assert found.path == "physics.f.prescribed_velocity.z0"
    assert "% below" in found.message and "only if the walls are parallel" in found.message and "finer mesh" in found.message
    assert "W-PRESCRIBED-FLOW" in "\n".join(r.log)


def test_d7_a_direct_call_with_the_tests_own_values():
    r = solve(ordered_duct("walls first"))
    q = QuadraticMesh3D(r.mesh)
    factor = own_factor(r)
    assert r.prescribed_flow["z0"]["velocity_factor"] == pytest.approx(factor, rel=1e-13)
    x = q.nodes
    rim = (np.abs(x[:, 0] * (1e-3 - x[:, 0])) < 1e-15) | (np.abs(x[:, 1] * (1e-3 - x[:, 1])) < 1e-15)
    given = {tuple(p): (0.0, 0.0, 0.0 if on else factor * 1e-3) for p, on in zip(x.tolist(), rim)}
    own = {**{w: (0.0, 0.0, 0.0) for w in WALLS},
           "z0": lambda points: np.array([given[tuple(p)] for p in np.asarray(points).reshape(-1, 3).tolist()])}
    direct = galerkin.stokes3d.solve_stokes_3d(q, dynamic_viscosity={"water": MU}, prescribed_velocity=own)
    scale = 1e-3
    assert np.max(np.abs(direct.velocity - r.velocity)) <= 1e-12 * scale
    print("D7 SHA-256 equal:", sha(direct.velocity) == sha(r.velocity) and sha(direct.pressure) == sha(r.pressure))
    assert sha(direct.velocity) == sha(r.velocity) and sha(direct.pressure) == sha(r.pressure)


# ----------------------------------------------------------------------------- F2

@pytest.mark.parametrize("kind", BOTH)
def test_f2_couette_is_exact(kind):
    U, H = 1e-3, 1e-3
    shear = MU * U / H
    doc = box(kind, "0.25 mm", {"z0": ZERO, "z1": ["1 mm/s", "0 m/s", "0 m/s"]}, lengths=(2, 1, 1),
              traction={"left": ["0 Pa", "0 Pa", f"{-shear!r} Pa"], "right": ["0 Pa", "0 Pa", f"{shear!r} Pa"]})
    r = solve(doc)
    x = p2_points(r)
    exact = np.zeros_like(x)
    exact[:, 0] = U * x[:, 2] / H
    assert np.max(np.abs(r.velocity - exact)) <= 1e-9 * U
    assert np.max(np.abs(r.pressure)) <= 1e-9 * shear


@pytest.mark.parametrize("kind", BOTH)
def test_f2_hydrostatic_box_is_exact(kind):
    rho_g, H = 9810.0, 1e-3
    walls = {k: ZERO for k in ("z0", "left", "right", "bottom", "top")}
    doc = box(kind, "0.25 mm", walls, body=["0 N/m^3", "0 N/m^3", f"{-rho_g!r} N/m^3"])
    r = solve(doc)
    z = vertices(r)[:, 2]
    assert np.max(np.abs(r.pressure - rho_g * (H - z))) <= 1e-9 * rho_g * H
    assert np.max(np.abs(r.velocity)) <= 1e-9 * rho_g * H ** 2 / MU


@pytest.mark.parametrize("kind", BOTH)
def test_f2_rigid_translation_is_exact(kind):
    U = np.array([1e-3, 2e-3, 3e-3])
    moving = ["1 mm/s", "2 mm/s", "3 mm/s"]
    doc = box(kind, "0.25 mm", {k: moving for k in ("z0", "z1", "left", "right", "bottom", "top")})
    r = solve(doc)
    assert not _flow_warnings(r) and len(r.prescribed_flow) == 6
    assert r.pressure_gauge == "zero mean"
    # post hoc (not registered): the corner split runs here (44 tetrahedra at 0.25 mm) and keeps the volume
    assert r.split_corner_tetrahedra > 0
    assert r.mesh.volumes().sum() == pytest.approx(1e-9, rel=1e-12, abs=0)
    assert np.max(np.abs(r.velocity - U)) <= 1e-10 * np.linalg.norm(U)
    assert np.max(np.abs(r.pressure)) <= 1e-9 * MU * np.linalg.norm(U) / 1e-3


# ----------------------------------------------------------------------------- F3, F4

def duct_constant():
    """k in Q = k a^4 G / mu for a square duct of side a (Q flow rate, G = -dp/dz)."""
    s = sum(math.tanh(n * math.pi / 2) / n ** 5 for n in range(1, 200, 2))
    return (1 - 192 / math.pi ** 5 * s) / 12


def developed_gradient(r, z0, z1):
    z = vertices(r)[:, 2]
    keep = (z >= z0 - 1e-12) & (z <= z1 + 1e-12)
    A = np.column_stack([np.ones(int(keep.sum())), z[keep]])
    return float(np.linalg.lstsq(A, r.pressure[keep], rcond=None)[0][1])


def duct_error(r, U, a=1e-3, window=(2e-3, 4e-3)):
    reference = -MU * U * a ** 2 / (duct_constant() * a ** 4)
    return developed_gradient(r, *window) / reference - 1


def test_duct_constant_is_the_known_value():
    assert duct_constant() == pytest.approx(0.0351443, abs=5e-8)


def test_f3_stokes_duct_at_h_quarter_mm():
    r = solve(shipped("flow_duct_stokes3d"))
    error = duct_error(r, 1e-3)
    print(f"F3 h=0.25 mm: dp/dz relative error {error:.4e}")
    assert abs(error) <= 2e-2
    q = r.volumetric_flow_rate
    assert abs(q["z1"] - 1e-9) <= 1e-9 * 1e-9
    assert abs(q["z0"] + 1e-9) <= 1e-9 * 1e-9


@pytest.mark.slow
def test_f3_stokes_duct_converges_at_h_eighth_mm(monkeypatch):
    """The finer level is solved with galerkin's MINRES: the sparse LU a document gets does not fit in 16 GB here."""
    pytest.importorskip("pyamg")
    coarse = duct_error(solve(shipped("flow_duct_stokes3d")), 1e-3)
    doc = shipped("flow_duct_stokes3d")
    doc["mesh"]["element_size"] = "0.125 mm"
    direct = galerkin.stokes3d.solve_stokes_3d
    monkeypatch.setattr(galerkin.stokes3d, "solve_stokes_3d",
                        lambda problem, **k: direct(problem, **{**k, "solver": "minres-amg", "relative_tolerance": 1e-10}))
    r = solve(doc)
    fine = duct_error(r, 1e-3)
    print(f"F3 h=0.125 mm: dp/dz relative error {fine:.4e} (h=0.25 mm: {coarse:.4e})")
    assert abs(fine) <= 1e-2
    assert abs(fine) < abs(coarse)
    assert abs(r.volumetric_flow_rate["z1"] - 1e-9) <= 1e-9 * 1e-9


@pytest.mark.slow
def test_f4_navier_stokes_duct_developed_gradient():
    r = solve(shipped("flow_duct_navier_stokes3d"))
    assert r.solved.iteration_count >= 1 and r.solved.newton_residuals[-1] <= 1e-10
    error = duct_error(r, 1e-2, window=(3e-3, 6e-3))
    print(f"F4 Re=10 h=0.25 mm: dp/dz relative error {error:.4e}; steps {r.solved.iteration_count}")
    assert abs(error) <= 2e-2


# ----------------------------------------------------------------------------- F5

def refused(doc, monkeypatch):
    def never(*a, **k):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(galerkin.stokes3d, "solve_stokes_3d", never)
    monkeypatch.setattr(galerkin.navier_stokes3d, "solve_navier_stokes_3d", never)
    with pytest.raises(DocumentError) as info:
        run(Document.from_dict(doc), verbose=False)
    exc = info.value
    if exc.diagnostics:
        d = exc.diagnostics[0]
        return d.code, d.path
    return exc.code, exc.path


def duct(kind=flow3d.STOKES):
    doc = shipped("flow_duct_stokes3d")
    doc["physics"]["flow"]["type"] = kind
    if kind == flow3d.NAVIER_STOKES:
        doc["materials"]["water"]["mass_density"] = "1000 kg/m^3"
    return doc


def _edit(doc, fn):
    doc = copy.deepcopy(doc)
    fn(doc)
    return doc


P = "physics.flow"
CASES = {
    "2d component": (lambda d: d["geometry"]["components"]["duct"].update(dimension="2d"),
                     ("E-CONTRACT", "geometry.components.duct.dimension")),
    "no prescribed_velocity": (lambda d: d["physics"]["flow"].pop("prescribed_velocity"),
                               ("E-KEY-MISSING", f"{P}.prescribed_velocity")),
    "unknown boundary": (lambda d: d["physics"]["flow"]["prescribed_velocity"].update(nowhere=ZERO),
                         ("E-SELECTION-UNKNOWN", f"{P}.prescribed_velocity.nowhere")),
    "two entries": (lambda d: d["physics"]["flow"]["prescribed_velocity"].update(z0=["0 m/s", "1 mm/s"]),
                    ("E-VALUE-FORM", f"{P}.prescribed_velocity.z0")),
    "element_order": (lambda d: d["physics"]["flow"].update(element_order=2), ("E-CONTRACT", f"{P}.element_order")),
    # the solver key (registration "iterative solvers for the 3D flow documents"): a value of another type's solver
    "solver": (lambda d: d["physics"]["flow"].update(solver="cg"), ("E-DOMAIN", f"{P}.solver")),
    "initial_velocity": (lambda d: d["physics"]["flow"].update(initial_velocity=ZERO),
                         ("E-CONTRACT", f"{P}.initial_velocity")),
    "schur_complement": (lambda d: d["physics"]["flow"].update(schur_complement="lsc"),
                         ("E-CONTRACT", f"{P}.schur_complement")),
    "no viscosity": (lambda d: d["materials"]["water"].pop("dynamic_viscosity"),
                     ("E-PROPERTY-MISSING", "materials.water.dynamic_viscosity")),
    "velocity and traction": (lambda d: d["physics"]["flow"]["traction"].update(z0=["0 Pa", "0 Pa", "0 Pa"]),
                              ("E-CONTRACT", f"{P}.traction.z0")),
    "sweep": (lambda d: d.update(study={"type": "sweep", "parameter": "x", "values": [1, 2]}),
              (None, "study")),
    "plots": (lambda d: d["results"].update(plots=True), ("E-CONTRACT", "results.plots")),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_f5_refusals(case, monkeypatch):
    edit, (code, path) = CASES[case]
    got = refused(_edit(duct(), edit), monkeypatch)
    if code is None:                       # a study refusal: its own code, at the study block
        assert got[1].startswith(path), got
    else:
        assert got == (code, path)


def test_f5_navier_stokes_needs_mass_density(monkeypatch):
    doc = duct(flow3d.NAVIER_STOKES)
    del doc["materials"]["water"]["mass_density"]
    assert refused(doc, monkeypatch) == ("E-PROPERTY-MISSING", "materials.water.mass_density")


def test_f5_enclosed_net_flux_is_refused_in_galerkins_words():
    doc = duct()
    doc["physics"]["flow"].pop("traction")
    doc["physics"]["flow"]["prescribed_velocity"]["z1"] = ZERO
    with pytest.raises(DocumentError) as info:
        solve(doc)
    assert (info.value.code, info.value.path) == ("E-CONTRACT", P)
    assert "zero net flux" in str(info.value)


def test_f5_size_is_refused_before_the_solve(monkeypatch):
    monkeypatch.setattr(flow3d, "MAXIMUM_UNKNOWNS", 1000)
    assert refused(duct(), monkeypatch) == ("E-MESH-COUNT", "mesh.element_size")


# ----------------------------------------------------------------------------- F6

def test_f6_save_writes_four_files_and_refuses_a_second(tmp_path):
    r = solve(box(flow3d.STOKES, "0.5 mm", {"z0": ZERO, "z1": ["1 mm/s", "0 m/s", "0 m/s"]}) | {
        "results": {"save_fields": True, "plots": False}})
    r.save(tmp_path)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "flow.stokes3d-result-v1"
    assert summary["field_layout"] == flow3d.FIELD_LAYOUT
    with np.load(tmp_path / "fields.npz") as f:
        assert f["velocity"].shape == (len(r.mesh.nodes) + len(r.edges), 3)
    with pytest.raises(FileExistsError):
        r.save(tmp_path)


# ----------------------------------------------------------------------------- cells across a passage (2026-12-23)

def cells_across(doc):
    return [d for d in solve(doc).summary()["diagnostics"] if d["code"] == "W-CELLS-ACROSS"]


@pytest.mark.parametrize("kind", BOTH)
def test_one_cell_across_the_duct_is_a_diagnostic_and_two_are_none(kind):
    """The duct's pressure drop is 12.5 % too high with one cell across it, 1.6 % with two."""
    doc = duct(kind)
    doc["mesh"]["element_size"] = "1 mm"
    [found] = cells_across(doc)
    assert (found["path"], found["severity"]) == ("mesh.element_size", "warning")
    assert "about 1.0 cells across (gap 0.001 m near" in found["message"]
    doc["mesh"]["element_size"] = "0.5 mm"
    assert cells_across(doc) == []


def test_a_transient_document_reports_one_cell_across():
    doc = shipped("transient_duct_startup3d")
    doc["mesh"]["element_size"] = "1 mm"
    doc["study"]["time"]["values"] = [0.0, 0.1, 0.2]
    assert [d["path"] for d in cells_across(doc)] == ["mesh.element_size"]


def test_a_second_run_of_a_document_replaces_its_cells_across_diagnostic():
    """``result.doc`` carries the first run's diagnostics into the next one: coarse twice, then fine."""
    doc = duct()
    doc["mesh"]["element_size"] = "1 mm"
    counted = lambda r: sum(d.code == "W-CELLS-ACROSS" for d in r.doc.diagnostics)     # noqa: E731
    first = solve(doc)
    second = run(first.doc, verbose=False)
    assert (counted(first), counted(second)) == (1, 1)
    second.doc.data["mesh"]["element_size"] = "0.5 mm"
    fine = run(second.doc, verbose=False)
    assert len(fine.mesh.tets) > len(second.mesh.tets) and counted(fine) == 0
    assert type(fine.doc.diagnostics) is type(first.doc.diagnostics) is DiagnosticList


def square_duct_along_x(size):
    """A 12 mm square water duct 36 mm long on the layers route (one 12 mm water layer along z), inlet left at 1 mm/s,
    outlet right, the other four sides walls."""
    zero, inlet = ["0 m/s", "0 m/s", "0 m/s"], ["1 mm/s", "0 m/s", "0 m/s"]
    component = {"dimension": "3d", "length_unit": "mm", "background": {"material": None},
                 "domain": {"xmin": 0, "xmax": 36, "ymin": 0, "ymax": 12, "zmin": 0, "zmax": 12},
                 "features": [{"name": "fluid", "type": "layers", "z0": 0,
                               "layers": [{"name": "fluid", "thickness": 12, "material": "water"}]}]}
    return {"openphysics": "0.3", "name": "square duct", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3"}},
            "physics": {"f": {"type": "flow.stokes3d",
                              "prescribed_velocity": {"bottom": zero, "top": zero, "z0": zero, "z1": zero, "left": inlet},
                              "traction": {"right": ["0 Pa"] * 3}}},
            "mesh": {"element_size": f"{size} mm"}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


@pytest.mark.parametrize("size", [2.9, 3.0])
def test_the_corner_of_a_prescribed_inlet_is_no_narrow_passage(size):
    """Four to eight cells across a square duct: the corner where the inlet meets two walls has a pocket of a few cells
    fed by one inlet face, behind faces with one free velocity node. It is no passage of the flow, so no warning (it
    said 1 free node near (0.001125, 0.00075, 0.0105) m until 2027-01-01)."""
    assert cells_across(square_duct_along_x(size)) == []
