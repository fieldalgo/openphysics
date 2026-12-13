# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Checks of the independent elastic solver of the stage 6b corpus (cad_structure_reference.py) against
closed forms, before it is used on the route's meshes (case IV2) and for the converged values
(cad_structure_values.py)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import cad_structure_oracle as O  # noqa: E402
import cad_structure_reference as R  # noqa: E402

E, NU, AL = 2e11, 0.3, 1.2e-5
SIZE = (0.02, 0.01, 0.005)


def plate(divisions=(4, 2, 2)):
    nodes, tets = R.box(SIZE, divisions)
    return nodes, tets, R.boundary_triangles(tets)


def held(nodes, tris, *planes):
    """Symmetry supports: (axis, value) planes holding the normal component."""
    return [(R.faces_on(nodes, tris, axis, value), {axis: 0.0}) for axis, value in planes]


@pytest.mark.parametrize("order", [1, 2])
def test_bar_in_tension_is_exact(order):
    nodes, tets, tris = plate()
    force = 1e4
    area = SIZE[1] * SIZE[2]
    r = R.solve(nodes, tets, E, NU, {}, [(R.faces_on(nodes, tris, 0, SIZE[0]), np.array([force / area, 0, 0]))],
                order=order, face_supports=held(nodes, tris, (0, 0.0), (1, 0.0), (2, 0.0)))
    p = {"F": force, "L": SIZE[0], "A": area, "E": E, "nu": NU}
    want = np.array([[O.bar_field(dict(p, x=x, y=y, z=z, axis=a)) for a in "xyz"] for x, y, z in r["nodes"]])
    assert np.max(np.abs(r["u"] - want)) <= 1e-9 * np.max(np.abs(want))
    assert np.allclose(r["stress"][:, 0], O.bar_stress(p), rtol=1e-9)
    assert np.max(np.abs(r["stress"][:, 1:])) <= 1e-9 * O.bar_stress(p)
    # the support's reaction balances the load, and the work of the stress equals the work of the forces
    assert np.allclose(r["reaction"].sum(axis=0), [-force, 0, 0], atol=1e-9 * force)
    load_work = float(np.sum((r["force"] + r["reaction"]) * r["u"]))
    assert abs(r["stress_work"] - load_work) <= 1e-9 * abs(load_work)
    assert abs(load_work - force * O.bar_extension(p)) <= 1e-9 * abs(load_work)


def test_patch_with_shear_and_offset_is_exact():
    nodes, tets, tris = plate((5, 3, 2))
    p = {"E": E, "nu": NU, "d0": 1e-6, "a": 2e-4, "g": 3e-4, "c": -1e-4}
    names = ("xx", "yy", "zz", "yz", "xz", "xy")
    stress = np.array([O.patch_stress(dict(p, comp=c)) for c in names])
    tensor = R.tensor(stress)
    loads = []
    for axis, value, normal in ((0, SIZE[0], [1, 0, 0]), (1, 0.0, [0, -1, 0]), (1, SIZE[1], [0, 1, 0]),
                                (2, SIZE[2], [0, 0, 1])):
        loads.append((R.faces_on(nodes, tris, axis, value), tensor @ np.array(normal, float)))
    supports = [(R.faces_on(nodes, tris, 0, 0.0), {0: p["d0"], 1: 0.0}), (R.faces_on(nodes, tris, 2, 0.0), {2: 0.0})]
    r = R.solve(nodes, tets, E, NU, {}, loads, face_supports=supports)
    want = np.array([[O.patch_field(dict(p, x=x, y=y, z=z, axis=a)) for a in "xyz"] for x, y, z in nodes])
    assert np.max(np.abs(r["u"] - want)) <= 1e-9 * np.max(np.abs(want))
    assert np.max(np.abs(r["stress"] - stress)) <= 1e-9 * np.max(np.abs(stress))


def test_patch_traction_force_is_the_stress_on_the_face():
    p = {"E": E, "nu": NU, "d0": 0.0, "a": 2e-4, "g": 3e-4, "c": -1e-4}
    names = ("xx", "yy", "zz", "yz", "xz", "xy")
    tensor = R.tensor(np.array([O.patch_stress(dict(p, comp=c)) for c in names]))
    for normal in ([1, 0, 0], [0, -1, 0], [0, 0, 1]):
        want = 3e-5 * tensor @ np.array(normal, float)
        got = [O.patch_traction_force(dict(p, A=3e-5, normal=normal, axis=a)) for a in "xyz"]
        assert np.allclose(got, want, rtol=1e-12, atol=1e-9)


def test_free_and_clamped_heated_bars_are_exact():
    nodes, tets, tris = plate()
    dt = 100.0
    r = R.solve(nodes, tets, E, NU, {}, [], expansion=AL, delta_t=dt,
                face_supports=held(nodes, tris, (0, 0.0), (1, 0.0), (2, 0.0)))
    want = np.array([[O.free_thermal_field({"alpha": AL, "dT": dt, "x": x, "y": y, "z": z, "axis": a}) for a in "xyz"]
                     for x, y, z in nodes])
    assert np.max(np.abs(r["u"] - want)) <= 1e-9 * np.max(np.abs(want))
    assert np.max(R.von_mises(r["stress"])) <= 1e-9 * E * AL * dt
    r = R.solve(nodes, tets, E, NU, {}, [], expansion=AL, delta_t=dt,
                face_supports=held(nodes, tris, (0, 0.0), (0, SIZE[0]), (1, 0.0), (2, 0.0)))
    p = {"E": E, "nu": NU, "alpha": AL, "dT": dt}
    want = np.array([[O.clamped_thermal_field(dict(p, x=x, y=y, z=z, axis=a)) for a in "xyz"] for x, y, z in nodes])
    assert np.max(np.abs(r["u"] - want)) <= 1e-9 * np.max(np.abs(want))
    principal = R.principal(r["stress"])
    assert np.allclose(principal[:, 2], O.clamped_thermal_stress(p), rtol=1e-9)
    assert np.max(np.abs(principal[:, :2])) <= 1e-9 * E * AL * dt
    right = np.unique(R.faces_on(nodes, tris, 0, SIZE[0]))
    assert np.isclose(r["reaction"][right, 0].sum(), -E * AL * dt * SIZE[1] * SIZE[2], rtol=1e-9)


def quarter_annulus(a, b, height, n_r, n_t, n_y):
    """A structured quarter tube about the y axis: r in [a, b], angle 0 to 90 degrees from +x towards -z."""
    nodes, tets = R.box((b - a, np.pi / 2, height), (n_r, n_t, n_y))
    r, t, y = nodes[:, 0] + a, nodes[:, 1], nodes[:, 2]
    mapped = np.stack([r * np.cos(t), y, -r * np.sin(t)], axis=1)
    p = mapped[tets]
    det = np.linalg.det(p[:, 1:] - p[:, :1])
    tets[det < 0] = tets[det < 0][:, [0, 2, 1, 3]]
    return mapped, tets


def test_lame_converges_at_order_two():
    a, b, height, pressure = 0.010, 0.015, 0.008, 1e8
    errors = []
    for n in (4, 8, 16):
        nodes, tets = quarter_annulus(a, b, height, n, 3 * n, n)
        tris = R.boundary_triangles(tets)
        radius = np.hypot(nodes[:, 0], nodes[:, 2])
        inner = tris[np.all(np.abs(radius[tris] - a) <= 1e-12, axis=1)]
        p = nodes[inner]
        normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        centre = p.mean(axis=1)
        outward = np.where((np.einsum("ij,ij->i", normal, centre * [1, 0, 1]) < 0)[:, None], normal, -normal)
        loads = [(inner[i:i + 1], -pressure * outward[i]) for i in range(len(inner))]
        supports = [(R.faces_on(nodes, tris, 2, 0.0), {2: 0.0}), (R.faces_on(nodes, tris, 0, 0.0), {0: 0.0}),
                    (R.faces_on(nodes, tris, 1, 0.0), {1: 0.0})]
        r = R.solve(nodes, tets, E, NU, {}, loads, face_supports=supports)
        ur = (r["u"][:, 0] * nodes[:, 0] + r["u"][:, 2] * nodes[:, 2]) / radius
        want = np.array([O.lame_radial_displacement({"P": pressure, "a": a, "b": b, "E": E, "nu": NU, "r": x})
                         for x in radius])
        errors.append(np.max(np.abs(ur - want)) / want.max())
    assert errors[-1] < 5e-3, errors
    assert np.log2(errors[-2] / errors[-1]) >= 1.5, errors


def test_lame_closed_form_meets_its_boundary_conditions():
    p = {"P": 1e8, "a": 0.01, "b": 0.015, "E": E, "nu": NU}
    for r, want in ((p["a"], -p["P"]), (p["b"], 0.0)):
        u = O.lame_radial_displacement(dict(p, r=r))
        dr = 1e-9
        du = (O.lame_radial_displacement(dict(p, r=r + dr)) - O.lame_radial_displacement(dict(p, r=r - dr))) / (2 * dr)
        sigma_r = E / (1 - NU ** 2) * (du + NU * u / r)  # plane stress: sigma_z = 0
        assert abs(sigma_r - want) <= 1e-5 * p["P"]
    def ur(r):
        return O.lame_radial_displacement(dict(p, r=r))

    hoop = E / (1 - NU ** 2) * (ur(p["a"]) / p["a"] + NU * (ur(p["a"] + 1e-9) - ur(p["a"] - 1e-9)) / 2e-9)
    assert abs(hoop - O.lame_hoop_stress(dict(p, r=p["a"]))) <= 1e-5 * p["P"]


def test_quadratic_cantilever_approaches_timoshenko():
    import cad_structure_values as V
    value = V.cantilever(4)
    theory = V.timoshenko_cantilever()
    assert 0.985 < -value / theory < 1.0
    beam = {"F": 100.0, "L": 0.1, "E": E, "nu": NU, "b": 0.01, "h": 0.01}
    assert abs(O.timoshenko_cantilever(beam) - theory) <= 1e-15


def test_bimetal_closed_forms_agree():
    import cad_structure_values as V
    kappa = O.timoshenko_bimetal_curvature({"t1": 0.002, "t2": 0.002, "E1": E, "E2": E, "a1": 1e-5, "a2": 2e-5,
                                            "dT": 100.0})
    assert abs(-kappa * 0.06 ** 2 / 2 - V.timoshenko_bimetal()) <= 1e-15
    assert abs(kappa - 1.5 * 1e-5 * 100.0 / 0.004) <= 1e-12


def test_heywood_factor_tends_to_kirsch():
    assert abs(O.heywood_gross_factor({"d": 1e-6, "W": 1.0}) - 3.0) <= 1e-5


def test_slab_end_displacement_integrates_the_series():
    import cad_physics_oracle as P
    p = {"rho_c": 1e6, "A": 2e-4, "L": 0.005, "T0": 300.0, "T1": 400.0, "k": 10.0, "t": 1.25}
    q = P.evaluate("slab_stored_heat", p)
    z = np.linspace(0, p["L"], 20001)
    temps = np.array([P.evaluate("slab_temperature", dict(p, x=x)) for x in z])
    integral = float(np.sum((temps[1:] + temps[:-1]) / 2 * np.diff(z))) - p["T0"] * p["L"]
    factor = AL * (1 + NU) / (1 - NU)
    assert abs(O.slab_end_displacement({"alpha": AL, "nu": NU, "Q": q, "rho_c": 1e6, "A": 2e-4})
               - factor * integral) <= 1e-6 * factor * integral


def test_p1_slab_identity_holds_on_a_mesh():
    """The end face's mean displacement of a laterally held slab equals alpha (1 + nu) / (1 - nu) times the
    integral of the tetrahedron-mean temperature rise over the face area, for any temperature field."""
    nodes, tets, tris = plate((4, 3, 5))
    rng = np.random.default_rng(6)
    rise = 50 + 50 * rng.random(len(nodes))
    mean_rise = rise[tets].mean(axis=1)
    supports = held(nodes, tris, (0, 0.0), (0, SIZE[0]), (1, 0.0), (1, SIZE[1]), (2, 0.0))
    r = R.solve(nodes, tets, E, NU, {}, [], expansion=AL, delta_t=mean_rise, face_supports=supports)
    _, vol = R.p1_gradients(nodes, tets)
    end = R.faces_on(nodes, tris, 2, SIZE[2])
    got = R.face_mean(r, end)[2]
    want = AL * (1 + NU) / (1 - NU) * float(vol @ mean_rise) / (SIZE[0] * SIZE[1])
    assert abs(got - want) <= 1e-9 * abs(want)
