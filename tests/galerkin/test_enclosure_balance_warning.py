# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``EnclosureBalanceWarning`` of the 3D enclosure radiation: an enclosure closed but for the error of its view
factors loses heat to (or takes it from) the ambient temperature.

The rule and its expected cases were registered before the implementation. It warns when a group of faces that see
each other is closed to within 2 % of its view, its row sums are not exact, and its heat to and from the ambient
exceeds 3 % of the heat its faces exchange with each other (of 1 % of their emission when they exchange less).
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
    return nodes, np.vstack([box, out]), ["box"]*len(box)+["wall"]*len(out)


def black(nodes, faces, temperature, *, tags=None, ambient=300.0, af=None):
    """The warnings of isothermal black faces (``af``: their view factors times areas, if known), their (F,) areas,
    their (F,) net outward heat in W and the balance of each group."""
    count = len(faces)
    corner = np.asarray(nodes)[faces]
    area = 0.5*np.linalg.norm(np.cross(corner[:, 1]-corner[:, 0], corner[:, 2]-corner[:, 0]), axis=1)
    enclosure = er.EnclosureRadiation3D(3*count, np.arange(3*count).reshape(-1, 3), area, np.ones(count),
                                        np.full(count, ambient),
                                        factors(nodes, faces, faces) if af is None else af, tags)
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
        assert "Is there a real opening this small?" in str(found[0].message)


@pytest.mark.parametrize("side,wall,error", [(0.5, 990.0, -0.845), (0.5, 900.0, -0.066), (0.5, 600.0, -0.0049),
                                             (0.8, 990.0, 0.689), (0.8, 600.0, 0.0040)])
def test_the_share_is_the_error_of_the_wall_heat(side, wall, error):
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
        assert (" they take " in messages[0]) == (side == 0.8) and (" they lose " in messages[0]) == (side == 0.5)


def test_an_isothermal_enclosure_warns_only_away_from_the_ambient():
    nodes, faces, tags = box_in_cube(0.5, 1)
    assert "more than ten times" in black(nodes, faces, 1000.0, tags=tags)[0][0]
    assert not black(nodes, faces, 300.0, tags=tags)[0]
    # the remedy the message names: the ambient at the temperature of the surfaces
    assert not black(nodes, faces, np.repeat([1000.0, 990.0], 12), tags=tags, ambient=990.0)[0]


def test_an_unobstructed_cavity_and_a_real_opening_are_silent():
    nodes, walls = cube_cavity((1, 1, 3))
    faces = np.vstack(walls)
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
    far, sides = cube_cavity(1)                                  # the outside of a cube 10 m away: sees nothing listed
    both, (_, outside) = merge((nodes, faces), (far+10.0, np.vstack(sides)[:, ::-1]))
    count = len(outside)
    af = np.zeros((len(faces)+count,)*2)
    af[:len(faces), :len(faces)] = factors(nodes, faces, faces)
    messages, _area, _heat, balances = black(both, np.vstack([faces, outside]),
                                             np.r_[np.repeat([1000.0, 990.0], 12), np.full(count, 900.0)],
                                             tags=tags+["outside"]*count, af=af)
    assert len(balances) == 1+count
    assert messages == black(nodes, faces, np.repeat([1000.0, 990.0], 12), tags=tags)[0]
