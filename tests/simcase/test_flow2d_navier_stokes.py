# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.navier_stokes2d``: steady Navier–Stokes flow on 2D material regions (the Stokes type and the
shared document route: ``test_flow2d_stokes.py``).

Registered before the implementation, never loosened:

- F1 (c): the channel-with-post document with water (Re about 12 on the post diameter) run through ``run``
  gives the velocity and pressure, bit for bit (SHA-256), of a direct ``solve_navier_stokes`` call on the
  mesh ``run`` handed to it, with arguments this test builds itself (its own corner callbacks).
- F2: planar Couette at Re = rho U H / mu = 100 is exact (the convective term vanishes): velocity within
  1e-10 U, pressure within 1e-10 mu U / H.
- F3: ``mass_density`` missing or not positive refused before the solve; a non-converging iteration (a
  stand-in engine raising galerkin's ``NavierStokesConvergenceError``) refused, E-DOMAIN at the physics
  entry with the number of steps. A real non-convergence is not produced here.

Recorded, not asserted (expectations written before the run):

- R1: the lid-driven cavity at Re 100 (``examples/simcase/flow_lid_cavity.json``, element L/32), the
  minimum of u / U on the vertical centre line against Ghia, Ghia & Shin (1982): -0.21090 at y = 0.4531;
  expected within 2 %, at 0.45 +- 0.03.
- R2: the Picard/Newton steps of R1 and F1 (c): expected 10 or fewer, last residual 1e-10 or below.
"""

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.navier_stokes  # noqa: E402
from galerkin.navier_stokes import NavierStokesConvergenceError  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402
from test_flow2d_stokes import ZERO, couette, own_corner_arguments  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
GHIA_MINIMUM, GHIA_Y = -0.21090, 0.4531


def example(name):
    doc = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    doc["results"]["save_fields"] = False
    return doc


def water_channel():
    """The channel with a post, as water at 10 mm/s: Re = rho U D / mu = 12 on the 1.2 mm post."""
    doc = example("flow_channel_post")
    doc["materials"] = {"glycerol": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3"}}
    p = doc["physics"]["flow"]
    p["type"] = "flow.navier_stokes2d"
    p["prescribed_velocity"]["left"] = ["10 mm/s", "0 mm/s"]
    return doc


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.float64)).tobytes()).hexdigest()


def test_f1c_bit_equal_to_a_direct_call(monkeypatch):
    calls = []
    original = galerkin.navier_stokes.solve_navier_stokes

    def spy(mesh, **kwargs):
        calls.append((mesh, kwargs))
        return original(mesh, **kwargs)
    monkeypatch.setattr(galerkin.navier_stokes, "solve_navier_stokes", spy)
    result = run(Document.from_dict(water_channel()), verbose=False)
    (mesh, kwargs), = calls
    walls = {"bottom": (0.0, 0.0), "top": (0.0, 0.0), "outer": (0.0, 0.0), "left": (0.01, 0.0)}
    own = {"dynamic_viscosity": {r: 1e-3 for r in mesh.region_names},
           "mass_density": {r: 1000.0 for r in mesh.region_names},
           "prescribed_velocity": own_corner_arguments(mesh, walls),
           "traction": {"right": (0.0, 0.0)}, "body_force_density": None, "coordinate_system": "cartesian"}
    assert set(own) == set(kwargs)
    direct = original(mesh, **own)
    assert sha(result.velocity) == sha(direct.velocity) and sha(result.pressure) == sha(direct.pressure)
    s = result.summary()
    print("R2 F1(c): steps", s["iteration_count"], "last residual", s["newton_residuals"][-1])


def test_f2_couette_at_re_100_is_exact():
    H, U, mu = 2e-3, 0.05, 1e-3                       # rho U H / mu = 100 with rho = 1000
    doc = couette("0.5 mm")
    doc["materials"]["w"]["mass_density"] = "1000 kg/m^3"
    p = doc["physics"]["f"]
    p["type"] = "flow.navier_stokes2d"
    p["prescribed_velocity"]["top"] = ["50 mm/s", "0 mm/s"]
    shear = mu * U / H
    p["traction"] = {"left": ["0 Pa", f"{-shear!r} Pa"], "right": ["0 Pa", f"{shear!r} Pa"]}
    r = run(Document.from_dict(doc), verbose=False)
    x = np.asarray(r.mesh.nodes, dtype=float)
    pts = np.concatenate([x, 0.5 * (x[r.edges[:, 0]] + x[r.edges[:, 1]])])
    assert np.max(np.abs(r.velocity - np.stack([U * pts[:, 1] / H, 0 * pts[:, 1]], axis=1))) <= 1e-10 * U
    assert np.max(np.abs(r.pressure)) <= 1e-10 * mu * U / H


def _codes(exc):
    found = getattr(exc, "diagnostics", None) or [exc]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}


@pytest.mark.parametrize("case, code", [("missing", "E-PROPERTY-MISSING"), ("zero", "E-DOMAIN"),
                                        ("negative", "E-DOMAIN")])
def test_f3_mass_density_is_required_and_positive(case, code, monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(galerkin.navier_stokes, "solve_navier_stokes", refuse)
    doc = example("flow_lid_cavity")
    if case == "missing":
        del doc["materials"]["water"]["mass_density"]
    else:
        doc["materials"]["water"]["mass_density"] = "0 kg/m^3" if case == "zero" else "-1 kg/m^3"
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    assert any(c == code and p is not None and p.startswith("materials.water") for c, p in _codes(err.value))


def test_f3_a_non_converging_iteration_is_e_domain_at_the_physics_entry(monkeypatch):
    def stand_in(mesh, **kwargs):
        raise NavierStokesConvergenceError("stand-in: the residual stagnated", [1.0, 0.5, 0.45, 0.44])
    monkeypatch.setattr(galerkin.navier_stokes, "solve_navier_stokes", stand_in)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(example("flow_lid_cavity")), verbose=False)
    assert ("E-DOMAIN", "physics.flow") in _codes(err.value)
    assert "does not converge" in str(err.value) and "4 steps" in str(err.value)


def test_a_stokes_document_reports_mass_density_unused():
    doc = copy.deepcopy(example("flow_lid_cavity"))
    doc["physics"]["flow"]["type"] = "flow.stokes2d"
    d = Document.from_dict(doc)
    assert any(x.code == "I-UNUSED-PROPERTY" and x.path == "materials.water.mass_density" for x in d.diagnostics)


def _p2_at(result, points):
    """The P2 velocity at ``points`` (m), by the quadratic shape functions of the containing triangle."""
    x = np.asarray(result.mesh.nodes, dtype=float)
    tri = np.asarray(result.mesh.triangles)
    n = len(x)
    edge = {tuple(sorted(map(int, e))): n + i for i, e in enumerate(result.edges)}
    out = []
    for p in points:
        a, b, c = x[tri[:, 0]], x[tri[:, 1]], x[tri[:, 2]]
        det = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1])
        l2 = ((p[0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (p[1] - a[:, 1])) / det
        l3 = ((b[:, 0] - a[:, 0]) * (p[1] - a[:, 1]) - (p[0] - a[:, 0]) * (b[:, 1] - a[:, 1])) / det
        l1 = 1 - l2 - l3
        k = int(np.flatnonzero((l1 >= -1e-12) & (l2 >= -1e-12) & (l3 >= -1e-12))[0])
        L = (l1[k], l2[k], l3[k])
        v = tri[k]
        dofs = [v[0], v[1], v[2], edge[tuple(sorted((int(v[0]), int(v[1]))))],
                edge[tuple(sorted((int(v[1]), int(v[2]))))], edge[tuple(sorted((int(v[2]), int(v[0]))))]]
        w = [L[0] * (2 * L[0] - 1), L[1] * (2 * L[1] - 1), L[2] * (2 * L[2] - 1), 4 * L[0] * L[1], 4 * L[1] * L[2],
             4 * L[2] * L[0]]
        out.append(sum(wi * result.velocity[d] for wi, d in zip(w, dofs)))
    return np.array(out)


def test_r1_ghia_centre_line_minimum_is_recorded(record_property):
    r = run(Document.from_dict(example("flow_lid_cavity")), verbose=False)
    L, U = 1e-3, 0.1
    ys = np.linspace(0.0, 1.0, 1001)[1:-1]
    u = _p2_at(r, np.stack([np.full_like(ys, 0.5 * L), ys * L], axis=1))[:, 0] / U
    i = int(np.argmin(u))
    s = r.summary()
    record_property("R1_u_min", float(u[i]))
    record_property("R1_y", float(ys[i]))
    record_property("R2_steps", s["iteration_count"])
    print(f"R1: u_min/U {u[i]:.5f} at y/L {ys[i]:.4f} (Ghia {GHIA_MINIMUM} at {GHIA_Y}; relative "
          f"{u[i] / GHIA_MINIMUM - 1:+.2e}); R2: steps {s['iteration_count']}, last residual "
          f"{s['newton_residuals'][-1]:.2e}")
