# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``EnclosureBalanceWarning`` of the 3D enclosure radiation: an enclosure closed but for the error of its view
factors loses heat to (or takes it from) the ambient temperature.

The rule and its expected cases were registered before the implementation. It warns when a group of faces that see
each other encloses a cavity or is closed to within 2 % of its view, its row sums are not exact, and its heat to and
from the ambient exceeds 3 % of the heat its faces, or those of one tag, exchange (nearly isothermal faces: of 1 % of
their emission when they exchange less).
Reference: between two black isothermal surfaces, the inner one seeing only the outer, the heat is
sigma (T1^4 - T2^4) A1 exactly, on a polyhedral mesh too.
"""
import functools
import warnings

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

import galerkin._enclosure_radiation3d as er
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermal3d import solve_steady_heat_3d

from enclosure3d_cases import cube_cavity, merge, two_shells

_computed = er.view_factor_areas
_view_factors = functools.lru_cache(maxsize=None)(
    lambda nodes, faces, blockers: _computed(np.frombuffer(nodes).reshape(-1, 3),
                                             np.frombuffer(faces, dtype=np.int64).reshape(-1, 3),
                                             np.frombuffer(blockers, dtype=np.int64).reshape(-1, 3)))


def factors(nodes, faces, blockers):
    return _view_factors(np.asarray(nodes, dtype=float).tobytes(), np.asarray(faces, dtype=np.int64).tobytes(),
                         np.asarray(blockers, dtype=np.int64).tobytes()).copy()


def box_in_cube(side, n):
    """A cube of ``side`` in the unit cube, n x n squares a wall: nodes, faces (the box's first) and their tags."""
    outer, inner = cube_cavity(n), cube_cavity(n)
    nodes, (out, box) = merge((outer[0], np.vstack(outer[1])),
                              ((inner[0]-0.5)*side+0.5, np.vstack(inner[1])[:, ::-1]))
    return *weld(nodes, np.vstack([box, out])), ["box"]*len(box)+["wall"]*len(out)


def weld(nodes, faces):
    """The same faces with the nodes of the walls' common edges shared, as in a mesh."""
    _unique, index = np.unique(np.round(nodes, 9), axis=0, return_inverse=True)
    index = index.ravel()
    kept = np.zeros((index.max()+1, 3))
    kept[index] = nodes
    return kept, index[faces]


def cube(corner=(0, 0, 0), side=1.0, *, cavity=False):
    """12 faces of a cube, wound out of it (a body), or into it (the wall of a cavity)."""
    nodes, walls = cube_cavity(1)
    faces = np.vstack(walls)
    return nodes*side+corner, faces if cavity else faces[:, ::-1]


def black(nodes, faces, temperature, *, tags=None, ambient=300.0, af=None, exterior=None):
    """The warnings of isothermal black faces (``af``: their view factors times areas, if known; ``exterior``: all
    exterior faces of the mesh, by default these), their (F,) areas,
    their (F,) net outward heat in W and the balance of each group."""
    count, seen = len(faces), faces if exterior is None else exterior
    corner = np.asarray(nodes)[faces]
    area = 0.5*np.linalg.norm(np.cross(corner[:, 1]-corner[:, 0], corner[:, 2]-corner[:, 0]), axis=1)
    enclosure = er.EnclosureRadiation3D(3*count, np.arange(3*count).reshape(-1, 3), area, np.ones(count),
                                        np.full(count, ambient),
                                        factors(nodes, faces, faces) if af is None else af, tags,
                                       
                                        lambda: er.enclosed_faces(nodes, faces, seen))
    T = np.repeat(np.broadcast_to(np.asarray(temperature, dtype=float), (count,)), 3)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        er.warn_closure(enclosure, T, stacklevel=1)
    assert all(w.category is er.EnclosureBalanceWarning for w in caught) and len(caught) <= 1
    return [str(w.message) for w in caught], area, area*enclosure.patch_flux(T), er.closure_balance(enclosure, T)


@pytest.mark.parametrize("wall,warned", [(990.0, True), (400.0, False)])
@pytest.mark.parametrize("model", [False, True], ids=["constant k", "k(T)"])
def test_the_solve_warns_of_the_heat_a_closed_gap_loses(monkeypatch, wall, warned, model):
    monkeypatch.setattr(er, "view_factor_areas", factors)
    mesh = two_shells(0, (0.4, 0.5, 1.0, 1.1), layers=1)
    k = ThermalConductivityModel(evaluate=lambda T: 1e5+0*T, temperature_range=(1.0, 5000.0),
                                 derivative=lambda T: 0*T) if model else 1e5
    fixed = {**{int(i): 1000.0 for i in np.unique(mesh.tagged_faces["inner_in"])},
             **{int(i): wall for i in np.unique(mesh.tagged_faces["outer_out"])}}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=fixed,
                                      enclosure_radiation={"inner_out": (0.8, 300.0), "outer_in": (0.8, 300.0)})
    rate = result.outward_enclosure_radiative_heat_rate
    share = rate.sum()/rate[:len(rate)//2].sum()               # the gap is closed: nothing should leave it
    assert (share > 0.03) == warned
    found = [w for w in caught if "view factors" in str(w.message)]
    assert len(found) == warned
    if warned:
        assert issubclass(found[0].category, er.EnclosureBalanceWarning) and found[0].filename == __file__
        assert "enclose a cavity without an opening" in str(found[0].message)


@pytest.mark.parametrize("side,wall,error", [(0.5, 990.0, -0.845), (0.5, 900.0, -0.066), (0.5, 600.0, -0.0049),
                                             (0.8, 990.0, 0.689), (0.8, 600.0, 0.0040),
                                             (0.9, 950.0, -0.419)])
def test_the_share_is_the_error_of_the_wall_heat(side, wall, error):
    # the gap of 0.05 leaves 4.3 % of the view open, but the faces enclose the cavity
    nodes, faces, tags = box_in_cube(side, 1)
    n = len(faces)//2
    messages, area, heat, (balance,) = black(nodes, faces, np.repeat([1000.0, wall], n), tags=tags)
    exact = SIGMA*(1000.0**4-wall**4)*area[:n].sum()
    assert -heat[n:].sum()/exact-1 == pytest.approx(error, rel=0.02)
    assert (balance["lost"]+balance["gained"])/balance["exchanged"] == pytest.approx(abs(error), rel=0.02)
    assert bool(messages) == (abs(error) > 0.03)
    if messages:
        assert f"{abs(error):.0%}"[:-2] in messages[0]
        assert ("a sum above 1 is impossible" in messages[0]) == (side == 0.8)
        assert (" they take " in messages[0]) == (error > 0) and (" they lose " in messages[0]) == (error < 0)


def test_an_isothermal_enclosure_warns_only_away_from_the_ambient():
    nodes, faces, tags = box_in_cube(0.5, 1)
    assert "more than ten times" in black(nodes, faces, 1000.0, tags=tags)[0][0]
    assert not black(nodes, faces, 300.0, tags=tags)[0]
    # the remedy the message names: the ambient at the temperature of the surfaces
    assert not black(nodes, faces, np.repeat([1000.0, 990.0], 12), tags=tags, ambient=990.0)[0]


def test_an_unobstructed_cavity_and_a_real_opening_are_silent():
    nodes, walls = cube_cavity((1, 1, 3))
    faces = np.vstack(walls)                                     # the walls' edges do not match: closed by the 2 % only
    af = factors(nodes, faces, faces)
    height = nodes[faces].mean(axis=1)[:, 2]
    for temperature in (1000.0, 1000.0-10*height, 4.0):
        assert not black(nodes, faces, temperature, af=af)[0]

    def opened(keep):                                            # nothing hides anything: the other factors stay
        messages, _area, _heat, (balance,) = black(nodes, faces[keep], 1000.0-10*height[keep], af=af[keep][:, keep])
        return messages, balance["open_fraction"]
    messages, share = opened(slice(1, None))                     # one of the larger triangles missing
    assert share == pytest.approx(0.5/5.5, abs=1e-5) and not messages
    messages, share = opened(slice(None, -1))                    # one of the smaller: the mesh error looks the same
    assert share == pytest.approx((1/18)/(6-1/18), abs=1e-5) and "Is there a real opening" in messages[0]


def test_each_enclosure_is_judged_by_itself():
    nodes, faces, tags = box_in_cube(0.5, 1)
    both, merged = merge((nodes, faces), cube((10.0,)*3))         # a body 10 m away: sees nothing listed
    both, joined = weld(both, np.vstack(merged))
    count = 12
    af = np.zeros((len(faces)+count,)*2)
    af[:len(faces), :len(faces)] = factors(nodes, faces, faces)
    messages, _area, _heat, balances = black(both, joined,
                                             np.r_[np.repeat([1000.0, 990.0], 12), np.full(count, 900.0)],
                                             tags=tags+["outside"]*count, af=af)
    assert len(balances) == 1+count
    assert messages == black(nodes, faces, np.repeat([1000.0, 990.0], 12), tags=tags)[0]


def test_small_hot_body_and_a_weakly_exchanging_tag():
    # what the body exchanges is far under 1 % of what the cube's wall emits
    nodes, walls, tags = box_in_cube(0.05, 1)
    messages, area, heat, (balance,) = black(nodes, walls, np.repeat([310.0, 300.0], 12), tags=tags, ambient=280.0)
    error = -heat[12:].sum()/(SIGMA*(310.0**4-300.0**4)*area[:12].sum())-1
    assert balance["exchanged"] < 0.002*balance["emitted"] and abs(error) > 0.1 and messages
    print(f"small body: {error:+.1%}")
    # a heater on the box exchanges 27.6 kW with the wall; the floor exchanges 126 W and loses 60 W
    nodes, faces, _tags = box_in_cube(0.5, 1)
    centre = nodes[faces].mean(axis=1)
    box = np.arange(len(faces)) < 12
    heater, floor = box & (centre[:, 2] > 0.74), ~box & (centre[:, 2] < 0.01)
    tags = np.where(heater, "heater", np.where(floor, "floor", np.where(box, "box", "wall"))).tolist()
    messages, _area, _heat, (balance,) = black(nodes, faces, np.where(heater, 1200.0, np.where(box, 610.0, 600.0)),
                                               tags=tags)
    assert (balance["lost"]+balance["gained"])/balance["exchanged"] < 0.03
    assert "the faces of 'floor' lose 60.2 W" in messages[0]


def enclosed(*parts, listed=None):
    """One truth value a part: whether all its listed faces are enclosed (None: none of its faces is listed)."""
    nodes, faces = weld(*(lambda merged: (merged[0], np.vstack(merged[1])))(merge(*parts)))
    keep = np.ones(len(faces), dtype=bool) if listed is None else np.asarray(listed)
    out = np.full(len(faces), np.nan)
    out[keep] = er.enclosed_faces(nodes, faces[keep], faces)
    return [None if np.isnan(p).all() else bool(np.nanmin(p)) for p in np.split(out, len(parts))]


def test_what_encloses():
    room, body, far = cube(cavity=True), cube((0.3,)*3, 0.4), cube((5.0, 0, 0))
    hollow, core = cube((0.4,)*3, 0.2, cavity=True), cube((0.45,)*3, 0.1)
    assert enclosed(room) == [True] and enclosed(body) == [False]                  # a closed surface seen from outside
    assert enclosed(body, far) == [False, False]                                   # two bodies in open space
    assert enclosed(room, body, cube((-1.0,)*3, 3.0), far) == [True, True, False, False]
    # every face around the empty region must be listed: a wall part, or a body in it, is missing
    without = np.ones(24, dtype=bool)
    without[0] = False
    assert enclosed(room, body, listed=without) == [False, False]
    assert enclosed(room, body, listed=np.repeat([True, False], 12)) == [False, None]
    # a hollow body: what lies in its own cavity is another region
    assert enclosed(room, body, hollow, core) == [True]*4
    nested = (room, body, hollow, core)
    assert enclosed(*nested, listed=np.repeat([True, True, True, False], 12)) == [True, True, False, None]
    assert enclosed(*nested, listed=np.repeat([True, True, False, False], 12)) == [True, True, None, None]
    # edges shared by four faces: two bodies in a room touch along an edge; so do two cavities (one listed: not told)
    assert enclosed(room, cube((0.2, 0.2, 0.3), 0.3), cube((0.5, 0.5, 0.3), 0.3)) == [True]*3
    assert enclosed(room, cube((1.0, 1.0, 0), cavity=True)) == [True, True]
    assert enclosed(room, cube((1.0, 1.0, 0), cavity=True), listed=np.repeat([True, False], 12)) == [False, None]
    # walls that touch without sharing nodes are not one surface
    nodes, faces = cube(cavity=True)
    assert not er.enclosed_faces(nodes, faces, faces).any()


def test_two_enclosures_and_one_with_an_opening():
    nodes, faces, tags = box_in_cube(0.9, 1)
    af = factors(nodes, faces, faces)
    count = len(faces)
    both = np.zeros((2*count,)*2)
    both[:count, :count] = both[count:, count:] = af
    names = [f"{part} {tag}" for part in ("hot", "cold") for tag in tags]
    nodes_two, faces_two = np.vstack([nodes, nodes+10.0]), np.vstack([faces, faces+len(nodes)])
    # the first, its wall at the ambient temperature, is right and exchanges far more; the second loses 42 %
    messages, *_rest = black(nodes_two, faces_two, np.repeat([1500.0, 300.0, 1000.0, 950.0], 12), tags=names, af=both)
    assert "'cold box', 'cold wall'" in messages[0] and "more of the enclosures" not in messages[0]
    messages, *_rest = black(nodes_two, faces_two, np.repeat([1000.0, 950.0, 1000.0, 950.0], 12), tags=names, af=both)
    assert "(1 more of the enclosures" in messages[0]
    # known limit: with a real opening (two wall faces not listed) the same error is not told from it
    keep = slice(None, -2)
    messages, _area, _heat, (balance,) = black(nodes, faces[keep], np.repeat([1000.0, 950.0], 12)[keep],
                                               af=af[keep][:, keep], exterior=faces)
    assert balance["open_fraction"] > 0.02 and not messages
