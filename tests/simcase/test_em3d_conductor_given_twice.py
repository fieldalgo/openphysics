# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One conductor under two names in the 3D eddy-current documents: refused by name."""
import json
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    return data, next(iter(data["physics"].values()))


def refused(data):
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(data), verbose=False)
    assert caught.value.code == "E-CONTRACT"
    return caught.value.path, str(caught.value)


@pytest.mark.parametrize("name", ["eddy_current_coaxial_line", "transient_eddy3d_coaxial_line_sine"])
@pytest.mark.parametrize("turned", [False, True])
def test_a_conductor_given_twice(name, turned):
    """The time-harmonic kind returned 8.5e9 ohm for 3.5e-6 ohm, the transient one refused with 'Singular matrix'."""
    data, entry = example(name)
    (first, spec), = entry["conductors"].items()
    entry["conductors"]["again"] = {**spec, "terminals": spec["terminals"][::-1] if turned else list(spec["terminals"])}
    path, text = refused(data)
    assert path.endswith(".conductors.again") and f"'again' and {first!r} are the same conductor" in text


W, S, E, N = "x.e12", "x.e3", "x.e6", "x.e9"             # the ends of the four arms


def cross(kind, conductors):
    """A copper cross, 20 mm across with arms of 6 mm by 4 mm, whose ends lie on flux walls."""
    points = [(-10, -3), (-3, -3), (-3, -10), (3, -10), (3, -3), (10, -3), (10, 3), (3, 3), (3, 10), (-3, 10), (-3, 3),
              (-10, 3)]
    physics = {"type": kind, "conductors": {
        name: {"region": "x", "terminals": list(ends), "current": current} for name, (ends, current) in conductors.items()},
        "flux_walls": ["x0", "x1", "y0", "y1", "z0", "z1"]}
    data = {"openphysics": "0.3", "name": "cross", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": "air"},
        "domain": {"xmin": -10, "xmax": 10, "ymin": -10, "ymax": 10, "zmin": -4, "zmax": 8},
        "features": [{"id": "x", "name": "x", "type": "extrude", "zmin": 0, "zmax": 4, "material": "cu",
                      "profile": {"type": "polygon", "points": [list(q) for q in points]}}],
        "selections": {"south_east": {"boundary": {"any": [E, S]}}}}}},
        "materials": {"cu": {"electrical_conductivity": "5.8e7 S/m"}, "air": {}},
        "physics": {"e": physics}, "mesh": {"element_size": "2 mm"}}
    if kind == "em.eddy_current3d":
        physics["frequency"] = "0.001 Hz"
    else:
        data["study"] = json.loads((EXAMPLES / "transient_eddy3d_coaxial_line_sine.json").read_text())["study"]
    return data


@pytest.mark.parametrize("kind", ["em.eddy_current3d", "em.transient_eddy3d"])
@pytest.mark.parametrize("second", [(W, S), (S, N)], ids=["one terminal shared", "no terminal shared"])
def test_one_piece_of_metal_in_two_entries(kind, second):
    """Beside the second entry that shares a terminal, the first one's resistance was 1.77e-5 ohm for 1.29e-5."""
    path, text = refused(cross(kind, {"a": ((W, E), "10 A"), "b": (second, "1 A")}))
    assert path == "physics.e.conductors.b" and "'b' and 'a' share metal at a terminal" in text


def test_two_faces_at_one_potential_are_one_terminal():
    """What the refusal advises. The four ends are a symmetric network: a conductance between neighbours and one between
    opposite ends, both from the resistances of single entries, give the resistance to two ends joined."""
    def resistance(*ends):
        return run(Document.from_dict(cross("em.eddy_current3d", {"a": (ends, "10 A")})), verbose=False).impedance()[0, 0].real
    straight, bent, joined = resistance(W, E), resistance(W, S), resistance(W, "south_east")
    import numpy as np
    from scipy.optimize import brentq

    def conductances(adjacent):
        opposite = 1.0 - adjacent                          # in units of 1 / straight
        order = [[0, adjacent, opposite, adjacent], [adjacent, 0, adjacent, opposite], [opposite, adjacent, 0, adjacent],
                 [adjacent, opposite, adjacent, 0]]        # W, S, E, N
        return np.diag(np.sum(order, axis=1)) - np.array(order)

    def between(matrix, i, j):
        kept = [k for k in range(len(matrix)) if k != j]
        load = np.array([float(k == i) for k in kept])
        return np.linalg.solve(matrix[np.ix_(kept, kept)], load)[kept.index(i)]
    adjacent = brentq(lambda g: between(conductances(g), 0, 1) - bent / straight, 0.05, 0.95)
    join = np.array([[1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1.0]])
    assert joined / straight == pytest.approx(between(join.T @ conductances(adjacent) @ join, 0, 1), rel=2e-3)


def test_metal_in_contact():
    """Two bodies of one region are two conductors. Two strands that touch are not, though they are two regions: each had
    2.3e-6 ohm for 1.15e-5."""
    from types import SimpleNamespace
    import numpy as np
    from simcase.em_magnetic3d import check_conductors_once
    pair = [("a", {"region": "x"}), ("b", {"region": "x"})]
    apart = SimpleNamespace(nodes=np.zeros((8, 3)), tets=np.array([[0, 1, 2, 3], [4, 5, 6, 7]]),
                            regions=np.array([0, 0]), region_names=["x"])
    check_conductors_once("p", apart, pair, {"a": ([[0, 1, 2]], [[0, 1, 3]]), "b": ([[4, 5, 6]], [[4, 5, 7]])})
    ends = {"a": ([[0, 1, 3]], [[0, 2, 3]]), "b": ([[0, 1, 4]], [[0, 2, 4]])}
    for other in ("x", "y"):
        touching = SimpleNamespace(nodes=np.zeros((5, 3)), tets=np.array([[0, 1, 2, 3], [0, 1, 2, 4]]),
                                   regions=np.array([0, int(other == "y")]), region_names=["x", "y"])
        with pytest.raises(DocumentError) as caught:
            check_conductors_once("p", touching, [pair[0], ("b", {"region": other})], ends)
        assert caught.value.path == "p.conductors.b" and ("which touch" in str(caught.value)) == (other == "y")


def test_metal_that_touches_the_conductor_and_a_flux_wall():
    """Nothing drives the second bar, but it ends on the walls: the first had 2.3e-6 ohm for 1.15e-5."""
    data = cross("em.eddy_current3d", {"x": (("x.bottom", "x.top"), "10 A")})
    part = data["geometry"]["components"]["c"]
    del part["selections"]
    part["features"] = [{"id": n, "name": n, "type": "extrude", "zmin": -4, "zmax": 8, "material": "cu",
                         "profile": {"type": "rect", "x": at, "y": -3, "w": 3, "h": 6}} for n, at in (("x", -3), ("q", 0))]
    path, text = refused(data)
    assert "in contact with other metal that meets a flux wall" in text


def test_two_bars_joined_away_from_their_terminals():
    """A third region bridges the middles of two bars, and the second ends are at one 0 V. With equal currents nothing
    crosses the middle of the bridge, so each bar is then one bar with half the bridge as a stub that nothing drives."""
    def impedance(bars, bridge):
        data = cross("em.eddy_current3d", {n: ((f"{n}.left", f"{n}.right"), "10 A") for n in bars})
        for n, entry in data["physics"]["e"]["conductors"].items():
            entry["region"] = n
        part = data["geometry"]["components"]["c"]
        del part["selections"]
        part["features"] = [{"id": n, "name": n, "type": "extrude", "zmin": 0, "zmax": 4, "material": "cu",
                             "profile": {"type": "rect", "x": x, "y": y, "w": w, "h": h}}
                            for n, (x, y, w, h) in {**bars, "bridge": bridge}.items()]
        return run(Document.from_dict(data), verbose=False).impedance().real
    low, high = (-10, -8, 20, 4), (-10, 4, 20, 4)
    both, stub = impedance({"p": low, "q": high}, (-2, -4, 4, 8)), impedance({"p": low}, (-2, -4, 4, 4))
    assert both[0, 1] == pytest.approx(both[1, 0], rel=1e-9) and both[0, 1] > 0.1 * both[0, 0]
    assert both[0, 0] + both[0, 1] == pytest.approx(stub[0, 0], rel=5e-3)
