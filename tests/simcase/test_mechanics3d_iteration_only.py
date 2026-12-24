# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The static 3D mechanics kinds above the factored bound: the iteration alone, or a refusal.

Up to ``simcase.mechanics3d.MAXIMUM_FACTORED_UNKNOWNS`` displacement unknowns (3 x nodes)
``mechanics.thermoelastic3d`` and ``mechanics.elasticity3d`` solve as before. Above it, and up to the
size bound ``MAXIMUM_UNKNOWNS``, they call galerkin with ``direct_fallback=False``: the elastic system is
solved by the iteration alone, whatever its reach from the supports, nothing is factored, and a system
the iteration does not solve is refused with ``E-MESH-COUNT`` at ``mesh.element_size`` in words that say
so. ``mechanics.modes3d`` factors, so its bound stays the factored one.

The model is a 36 x 10 x 10 mm steel bar held on its end face (reach 3.6 thicknesses: factored by
default), about 8,100 nodes on the extrude route, with the factored bound lowered in the test so that
the bar is above it. The node count is read from the mesh, not fixed: the same document meshes to 8,107
nodes (24,321 unknowns) on macOS arm64 and 8,118 (24,354) on Linux x86_64.

I1 the two constants and the modes bound;
I2 at or below the factored bound galerkin is called with ``direct_fallback=True``, above it with False;
I3 above it the bar is solved with no factorization, and its displacement is within 1e-9 of the largest
   displacement of the factored solve (both kinds);
I4 a bar the iteration does not solve (Poisson's ratio 0.499) is refused in the words above, with no
   factorization (both kinds);
I5 above the size bound the refusal is the size bound's, before any solve; I6 the modes kind refuses
   above the factored bound and is not given the argument.
I7 the iteration gives a first solve three fifths of its cap only up to the factored bound of its element
   order, where a factorization can follow; above that bound it keeps the whole cap (element_order 1 and 2).
"""
import copy

import numpy as np
import pytest

import galerkin._elasticity3d as e3
import galerkin._spd_solve as spd
import galerkin.elasticity3d
import galerkin.thermoelasticity3d
import simcase.mechanics3d as m3
from simcase import Document, DocumentError, run



def bar(kind, nu=0.3):
    steel = {"youngs_modulus": "200 GPa", "poisson_ratio": nu}
    if kind == "mechanics.thermoelastic3d":
        steel.update({"thermal_conductivity": "50 W/(m K)", "linear_expansion_coefficient": "12 ppm/K"})
        physics = {"type": kind, "stress_free_temperature": "300 K", "prescribed_temperature": {"left": "350 K"},
                   "supports": {"left": "fixed"}}
    elif kind == "mechanics.elasticity3d":
        physics = {"type": kind, "supports": {"left": "fixed"},
                   "body_force_density": ["0 N/m^3", "0 N/m^3", "-7.8e4 N/m^3"]}
    else:
        steel["mass_density"] = "7850 kg/m^3"
        physics = {"type": kind, "supports": {"left": "fixed"}, "mode_count": 2}
    return {"openphysics": "0.3", "name": "bar held on its end",
            "geometry": {"version": 1, "components": {"bar": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 36, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": "body", "thickness": 10, "material": "steel"}]}]}}},
            "materials": {"steel": steel}, "physics": {"s": physics}, "mesh": {"element_size": "1 mm"}}


STATIC = ("mechanics.thermoelastic3d", "mechanics.elasticity3d")


@pytest.fixture(scope="module")
def sizes():
    """(nodes, unknowns) of the bar's mesh on this platform (every kind meshes the same geometry), from one
    default solve, set up before the function-scoped factorization spy."""
    nodes = len(run(Document.from_dict(bar(STATIC[1])), verbose=False).node_coordinates)
    return nodes, 3 * nodes


@pytest.fixture
def factored(monkeypatch):
    built, factor = [], e3._definite_factor
    monkeypatch.setattr(e3, "_definite_factor", lambda operator, dissected: built.append(operator.shape[0]) or factor(operator, dissected))
    return built


def solved(kind, nu=0.3):
    return run(Document.from_dict(bar(kind, nu)), verbose=False)


def test_i1_the_two_bounds():
    assert m3.MAXIMUM_FACTORED_UNKNOWNS == 100_000 < m3.MAXIMUM_UNKNOWNS
    assert m3._modes_bound() == m3.MAXIMUM_FACTORED_UNKNOWNS


@pytest.mark.parametrize("kind", STATIC)
def test_i2_the_argument_follows_the_factored_bound(monkeypatch, kind, sizes):
    _, UNKNOWNS = sizes
    module, name = ((galerkin.thermoelasticity3d, "solve_thermoelasticity_3d") if kind == STATIC[0]
                    else (galerkin.elasticity3d, "solve_elasticity_3d"))
    seen, real = [], getattr(module, name)

    def spy(*args, **kwargs):
        seen.append(kwargs["direct_fallback"])
        return real(*args, **kwargs)
    monkeypatch.setattr(module, name, spy)
    monkeypatch.setattr(m3, "MAXIMUM_FACTORED_UNKNOWNS", UNKNOWNS)
    at = solved(kind)
    assert 3 * len(at.node_coordinates) == UNKNOWNS and seen == [True]
    monkeypatch.setattr(m3, "MAXIMUM_FACTORED_UNKNOWNS", UNKNOWNS - 1)
    solved(kind)
    assert seen == [True, False]


@pytest.mark.parametrize("kind", STATIC)
def test_i3_above_the_factored_bound_the_bar_is_iterated_and_agrees_with_the_factored_solve(monkeypatch, factored, kind, sizes):
    _, UNKNOWNS = sizes
    reference = np.asarray(solved(kind).displacement)
    assert len(factored) == 1 and factored[0] > 10_000              # reach 3.6: factored by default
    monkeypatch.setattr(m3, "MAXIMUM_FACTORED_UNKNOWNS", UNKNOWNS - 1)
    iterated = np.asarray(solved(kind).displacement)
    assert len(factored) == 1                                       # nothing more was factored
    difference = float(np.max(np.abs(iterated - reference)) / np.max(np.abs(reference)))
    print("ITERATION-ONLY", {"kind": kind, "relative_difference": difference})
    assert difference <= 1e-9


@pytest.mark.parametrize("kind", STATIC)
def test_i4_a_bar_the_iteration_does_not_solve_is_refused_and_nothing_is_factored(monkeypatch, factored, kind, sizes):
    NODES, UNKNOWNS = sizes
    monkeypatch.setattr(m3, "MAXIMUM_FACTORED_UNKNOWNS", UNKNOWNS - 1)
    with pytest.raises(DocumentError) as err:
        solved(kind, nu=0.499)
    assert (err.value.code, err.value.path) == ("E-MESH-COUNT", "mesh.element_size")
    assert str(err.value).endswith(
        f"mesh.element_size: {NODES:,} nodes × 3 = {UNKNOWNS:,} displacement unknowns are above {UNKNOWNS - 1:,}, "
        "where the elastic system is solved by iteration alone, and the iteration did not solve this model. Use a "
        "larger mesh.element_size; very thin or soft layers, and parts far from every support, make the iteration "
        'slow. Or set physics.s.preconditioner to "amg", which solves many of them (it needs galerkin[amg]).')
    assert factored == []


@pytest.mark.parametrize("kind", STATIC)
def test_i5_above_the_size_bound_the_refusal_is_the_size_bound_s(monkeypatch, factored, kind, sizes):
    _, UNKNOWNS = sizes
    monkeypatch.setattr(m3, "MAXIMUM_FACTORED_UNKNOWNS", 300)
    monkeypatch.setattr(m3, "MAXIMUM_UNKNOWNS", UNKNOWNS - 1)
    with pytest.raises(DocumentError) as err:
        solved(kind)
    assert (err.value.code, err.value.path) == ("E-MESH-COUNT", "mesh.element_size")
    assert f"{UNKNOWNS:,} displacement unknowns; the limit is {UNKNOWNS - 1:,}." in str(err.value)
    assert factored == []


def test_i6_the_modes_kind_keeps_the_factored_bound(monkeypatch, sizes):
    _, UNKNOWNS = sizes
    monkeypatch.setattr(m3, "MAXIMUM_FACTORED_UNKNOWNS", UNKNOWNS - 1)
    with pytest.raises(DocumentError) as err:
        solved("mechanics.modes3d")
    assert (err.value.code, err.value.path) == ("E-MESH-COUNT", "mesh.element_size")
    assert f"{UNKNOWNS:,} displacement unknowns; the limit is {UNKNOWNS - 1:,}." in str(err.value)
    monkeypatch.setattr(m3, "MAXIMUM_FACTORED_UNKNOWNS", UNKNOWNS)
    solved("mechanics.modes3d")                                     # at the bound: taken


@pytest.mark.parametrize("order,bound,size", [(1, "MAXIMUM_FACTORED_UNKNOWNS", "1 mm"),
                                              (2, "MAXIMUM_FACTORED_UNKNOWNS_P2", "2 mm")])
def test_i7_the_early_stop_ends_at_the_factored_bound(monkeypatch, order, bound, size):
    doc = bar(STATIC[0])
    doc["geometry"]["components"]["bar"]["domain"]["xmax"] = 24         # reach 2.4: iterated by default
    doc["physics"]["s"]["element_order"] = order
    doc["mesh"]["element_size"] = size
    made, first, original, pcg = [], [], spd.RepeatedSolve.__init__, spd.pcg

    def record(self, *args, **options):
        original(self, *args, **options)
        made.append(self)

    def recorded(A, diagonal, b, maxiter, *rest):
        first.append((A.shape[0], maxiter))
        return pcg(A, diagonal, b, maxiter, *rest)
    monkeypatch.setattr(spd.RepeatedSolve, "__init__", record)
    monkeypatch.setattr(spd, "pcg", recorded)

    def limit_of_the_first_elastic_solve():
        made.clear(), first.clear()
        run(Document.from_dict(doc), verbose=False)
        n = made[0].unknowns
        assert n > spd.ITERATIVE_ABOVE and made[0].factorizations == 0
        return next(limit for size, limit in first if size == n), spd.iteration_cap(n)
    limit, cap = limit_of_the_first_elastic_solve()
    assert limit == spd.first_solve_limit(cap) == 3 * cap // 5
    monkeypatch.setattr(m3, bound, 9_999)
    limit, cap = limit_of_the_first_elastic_solve()
    assert limit == cap
