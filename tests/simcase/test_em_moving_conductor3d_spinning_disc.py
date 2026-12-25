"""W-MOVING-THIN on a body that rotates in applied_flux_density across its axis: the warning quotes the spinning
disc's measured errors (+285 %, +74 % and +31 % with one, two and three elements through a 10 mm copper disc of
r 60 mm, against an exact series of the slow limit), which are far above the translating plate's."""
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("compiled kernel required", allow_module_level=True)

from simcase import Document, run  # noqa: E402


def _disc(field, thickness=10, size="12 mm", half=100):
    return {"openphysics": "0.3", "name": "copper disc 10 mm thick spinning in a field",
            "geometry": {"version": 1, "components": {"box": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": -half, "xmax": half, "ymin": -half, "ymax": half, "zmin": -half, "zmax": half},
                "background": {"material": "air"},
                "features": [{"name": "disc", "type": "cylinder", "cx": 0, "cy": 0, "r": 60, "zmin": -thickness / 2,
                              "zmax": thickness / 2, "material": "copper"}]}}},
            "materials": {"copper": {"electrical_conductivity": "5.8e7 S/m"}, "air": {}},
            "physics": {"spin": {"type": "em.moving_conductor3d",
                                 "motion": {"disc": {"region": "disc", "rotation": {
                                     "axis_point": ["0 mm", "0 mm", "0 mm"], "axis_direction": [0, 0, 1],
                                     "angular_velocity": "0.05 rad/s"}}},
                                 "applied_flux_density": field,
                                 "flux_walls": ["x0", "x1", "y0", "y1", "z0", "z1"]}},
            "mesh": {"element_size": size}}


def test_a_disc_spinning_in_a_field_across_its_axis_quotes_the_disc_errors():
    result = run(Document.from_dict(_disc(["1 mT", "0 mT", "0 mT"])), verbose=False)
    (found,) = [w for w in result.warnings if w.code == "W-MOVING-THIN"]
    assert found.path == "physics.spin.motion.disc"
    assert "rotates in applied_flux_density across its axis" in found.message
    assert "+285 % with one element through its thickness, +74 % with two and +31 % with three" in found.message
    assert "about 8 to be within 5 %" in found.message


def test_a_field_along_the_axis_keeps_the_plate_words():
    result = run(Document.from_dict(_disc(["0 mT", "0 mT", "1 mT"])), verbose=False)
    (found,) = [w for w in result.warnings if w.code == "W-MOVING-THIN"]
    assert "across its axis" not in found.message and "+12.2 % with one element" in found.message


def test_a_thick_spinning_cylinder_warns_from_the_potential_error_where_the_count_does_not():
    # r 60 mm, 60 mm long, 15 mm cells: about 4.5 elements through, so the count rule is silent; its loss is +15 %
    # against the exact series, and the quadratic potential's estimate says about 16 %
    result = run(Document.from_dict(_disc(["1 mT", "0 mT", "0 mT"], thickness=60, size="15 mm", half=110)),
                 verbose=False)
    (found,) = [w for w in result.warnings if w.code == "W-MOVING-THIN"]
    assert found.path == "physics.spin.motion.disc"
    assert found.message.startswith("A quadratic potential removes") and "may be about 16% too high" in found.message
    pe = result.summary()["motions"]["disc"]["potential_error"]
    assert pe["status"] == "ok" and 0.15 < pe["relative_excess"] < 0.17



def test_the_count_rule_rounds_ties_and_the_estimate_does_not_depend_on_the_axis():
    import numpy as np
    from simcase.em_moving_conductor3d import count_below_limit
    from simcase.moving_conductor_potential import potential_error
    # ties: a mesh made for two elements through counts 1.995 to 2.004 by the median; it does not warn
    assert not count_below_limit(1.9989) and not count_below_limit(2.0) and count_below_limit(1.994)
    assert count_below_limit(1.0)
    # the estimate is the same after a rotation of the whole problem (nodes, J, B, velocities)
    n = 4
    xs = np.linspace(0.0, 0.1, n + 1)
    X = np.array([[x, y, z] for x in xs for y in xs for z in np.linspace(0, 0.01, 3)])
    idx = lambda i, j, k: (i * (n + 1) + j) * 3 + k                                   # noqa: E731
    T = []
    for i in range(n):
        for j in range(n):
            for k in range(2):
                v = [idx(i + a, j + b, k + c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
                T += [[v[0], v[1], v[3], v[7]], [v[0], v[1], v[5], v[7]], [v[0], v[2], v[3], v[7]],
                      [v[0], v[2], v[6], v[7]], [v[0], v[4], v[5], v[7]], [v[0], v[4], v[6], v[7]]]
    T = np.array(T)
    sigma = np.full(len(T), 5.8e7)
    w, B0 = np.array([0.0, 0.0, 0.05]), np.array([1e-3, 0.0, 0.0])
    vv = np.cross(w, X[T] - [0.05, 0.05, 0.005])                                       # (T, 4, 3)
    B = np.tile(B0, (len(T), 1))
    J = sigma[:, None] * np.cross(vv.mean(axis=1), B)                                  # the current without charge
    first = potential_error(X, T, np.ones(len(T), bool), J, B, sigma, vv)
    c, s_ = np.cos(0.7), np.sin(0.7)
    R = np.array([[1, 0, 0], [0, c, -s_], [0, s_, c]]) @ np.array([[c, 0, s_], [0, 1, 0], [-s_, 0, c]])
    turned = potential_error(X @ R.T, T, np.ones(len(T), bool), J @ R.T, B @ R.T, sigma, vv @ R.T)
    assert first["status"] == turned["status"] == "ok"
    assert abs(turned["gamma"] / first["gamma"] - 1) < 1e-10 and abs(turned["G"] / first["G"] - 1) < 1e-10


def _plate_mesh(n=6, lx=0.05, ly=0.05, lz=0.004):
    import numpy as np
    xs, ys, zs = np.linspace(0, lx, n + 1), np.linspace(0, ly, n + 1), np.linspace(0, lz, 3)
    X = np.array([[x, y, z] for x in xs for y in ys for z in zs])
    idx = lambda i, j, k: (i * (n + 1) + j) * 3 + k                                   # noqa: E731
    T = []
    for i in range(n):
        for j in range(n):
            for k in range(2):
                v = [idx(i + a, j + b, k + c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
                T += [[v[0], v[1], v[3], v[7]], [v[0], v[1], v[5], v[7]], [v[0], v[2], v[3], v[7]],
                      [v[0], v[2], v[6], v[7]], [v[0], v[4], v[5], v[7]], [v[0], v[4], v[6], v[7]]]
    return X, np.array(T)


def test_a_uniform_current_through_flux_walls_is_no_error_and_without_the_walls_it_is_not_usable():
    # the exact current of a plate moving through a uniform field normal to it, leaving through flux walls at y = 0
    # and y = ly: uniform, so a gradient; psi = 0 on the walls keeps it (G = 0), a free surface would remove it all
    import numpy as np
    from simcase.moving_conductor_potential import potential_error
    X, T = _plate_mesh()
    sigma, v, B0 = np.full(len(T), 5.8e7), np.array([0.01, 0.0, 0.0]), np.array([0.0, 0.0, 0.01])
    vv = np.broadcast_to(v, (len(T), 4, 3)).copy()
    B = np.tile(B0, (len(T), 1))
    J = sigma[:, None] * np.cross(vv.mean(axis=1), B)
    faces = np.concatenate([T[:, f] for f in ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))])
    ys = X[faces][:, :, 1]
    walls = faces[np.all(ys < 1e-12, axis=1) | np.all(ys > 0.05 - 1e-12, axis=1)]
    kept = potential_error(X, T, np.ones(len(T), bool), J, B, sigma, vv, zero_faces=walls)
    assert kept["status"] == "ok" and kept["G"] <= 1e-12 * kept["P"] and kept["gamma"] <= 1e-12
    free = potential_error(X, T, np.ones(len(T), bool), J, B, sigma, vv)
    assert free["status"] == "not usable" and free["gamma"] is None


def test_a_round_off_current_is_below_the_floor():
    # where the exact current is zero, gamma would be noise: P below 1e-6 of sigma |v x B|^2 V is not judged
    import numpy as np
    from simcase.moving_conductor_potential import potential_error
    X, T = _plate_mesh()
    sigma, v, B0 = np.full(len(T), 5.8e7), np.array([0.01, 0.0, 0.0]), np.array([0.0, 0.01, 0.0])
    vv = np.broadcast_to(v, (len(T), 4, 3)).copy()
    J = 1e-12 * 5.8e7 * 0.01 * 0.01 * np.random.default_rng(0).standard_normal((len(T), 3))
    r = potential_error(X, T, np.ones(len(T), bool), J, np.tile(B0, (len(T), 1)), sigma, vv)
    assert r["status"] == "below the floor" and r["gamma"] is None
