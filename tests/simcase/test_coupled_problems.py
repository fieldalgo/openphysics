# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The documents examples/simcase/coupled_*.json give the published values of their coupled problems.

The criteria with their verdicts, on fine meshes, are in docs/packages/simcase/coupled_problems.md. Here every document runs as
shipped. The textbook values of the two flows hold far from the ends and for walls that conduct no heat along the flow; the tube and the
conductor of the documents are short. What they should give is solved here by finite volumes that share no code with the package.
"""
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
NAMES = sorted(path.stem.removeprefix("coupled_") for path in EXAMPLES.glob("coupled_*.json"))
#: shares of the published value that the coarse shipped meshes need instead of the bounds of the fine ones
SHIPPED = {("heated_tube", "hoop stress inside, per degree"): 0.08}
WATER, CAPACITY = 0.6, 4.1e6                            # W/(m K), J/(m^3 K)


@pytest.fixture
def problems(monkeypatch):
    monkeypatch.syspath_prepend(str(EXAMPLES))
    import coupled_problems
    return coupled_problems


def along(flow, step, cells):
    """Heat carried by {flow} (W/K) through a row of cells from a 0 K inlet, central differences."""
    middle = np.r_[0.5, np.zeros(cells - 2), 0.5]
    return flow*sp.diags([middle, np.full(cells - 1, 0.5), np.full(cells - 1, -0.5)], [0, 1, -1])/step


def conduction(cells, step):
    return sp.diags([np.r_[1, np.full(cells - 2, 2.0), 1], -np.ones(cells - 1), -np.ones(cells - 1)], [0, 1, -1])/step**2


def tube(fluid=24, solid=36, cells=160, length=16e-3, at=10e-3):
    """Nusselt number at a height of the heated tube, and the plane-strain hoop stress of its wall per degree, both faces (psi)."""
    a, b, speed, flux, half = 1e-3, 1e-2/3, 2.5e-3, 1000.0, 1.5e-3
    edge = np.r_[np.linspace(0, a, fluid + 1), np.linspace(a, b, solid + 1)[1:]]
    r, area, n, step = (edge[1:] + edge[:-1])/2, np.pi*np.diff(edge**2), fluid + solid, length/cells
    k = np.r_[np.full(fluid, WATER), np.ones(solid)]
    flow = np.r_[CAPACITY*speed*np.pi*a*a*np.diff(2*(edge[:fluid + 1]/a)**2 - (edge[:fluid + 1]/a)**4), np.zeros(solid)]
    across = 2*np.pi/(np.log(edge[1:-1]/r[:-1])/k[:-1] + np.log(r[1:]/edge[1:-1])/k[1:])
    radial = sp.diags([np.r_[across, 0] + np.r_[0, across], -across, -across], [0, 1, -1])
    first = sp.diags([np.r_[1.0, np.zeros(cells - 1)]], [0])
    matrix = (sp.kron(radial, sp.identity(cells)) + sp.kron(sp.diags([k*area], [0]), conduction(cells, step))
              + sp.kron(sp.diags([flow], [0]), along(1.0, step, cells)) + sp.kron(sp.diags([2*k*area*(flow > 0)/step**2], [0]), first))
    load = np.zeros((n, cells))
    load[-1] = flux*2*np.pi*b
    T = spla.spsolve(matrix.tocsc(), load.ravel()).reshape(n, cells)
    z = (np.arange(cells) + 0.5)*step
    mixed = flow @ T/flow.sum()
    inner, outer = 1/np.log(a/r[fluid - 1])*WATER, 1/np.log(r[fluid]/a)
    wall = (inner*T[fluid - 1] + outer*T[fluid])/(inner + outer)
    here = lambda values, x=at: np.interp(x, z, values)
    heat = flow.sum()*(here(mixed, at + half) - here(mixed, at - half))/(2*half)
    profile = np.array([here(row) for row in T[fluid:]])
    slope = np.polyfit(np.log(r[fluid:]), profile, 1)[0]
    mean, scale = profile @ area[fluid:]/area[fluid:].sum(), 206.84271e9*1.435e-5/0.7/6894.757/(slope*np.log(b/a))
    faces = np.array([here(wall), profile[-1] + slope*np.log(b/r[-1])])
    return heat/(np.pi*WATER*(here(wall) - here(mixed))), scale*(mean - faces)


def duct(n=12, cells=120, length=24e-3, at=16e-3, wall=90.0, rise=0.006):
    """Nusselt number at a place of the square duct and the current of the conductor around it; the wall has one temperature
    over its section (nickel conducts 150 times as well as water). One quarter of the section."""
    a, volts, half = 1e-3, 0.026, 1.5e-3
    d, step, metal = a/n, length/cells, 5e-6/4
    line = sp.diags([np.r_[1, np.full(n - 2, 2.0), 3], -np.ones(n - 1), -np.ones(n - 1)], [0, 1, -1])
    inside = (sp.kron(line, sp.identity(n)) + sp.kron(sp.identity(n), line)).tocsc()
    edge = np.asarray(inside.sum(axis=1)).ravel()       # 2 for each face on the wall
    speed = spla.spsolve(inside, np.ones(n*n))
    speed *= 3.65854e-3/speed.mean()
    section = WATER*sp.bmat([[inside, -edge[:, None]], [-edge[None], [[edge.sum()]]]])
    flow = CAPACITY*np.r_[speed*d*d, 0]
    conducts = np.r_[np.full(n*n, WATER*d*d), wall*metal]
    first = sp.diags([np.r_[1.0, np.zeros(cells - 1)]], [0])
    solve = spla.factorized((sp.kron(sp.identity(cells), section) + sp.kron(conduction(cells, step), sp.diags([conducts], [0]))
                             + sp.kron(along(1.0, step, cells), sp.diags([flow], [0]))
                             + sp.kron(first, sp.diags([2*conducts*(flow > 0)/step**2], [0]))).tocsc())
    hot = np.zeros(cells)
    for _ in range(40):
        resistivity = (1 + rise*hot)/14285714
        density = volts/(resistivity*step).sum()
        load = np.zeros((cells, n*n + 1))
        load[:, -1] = density**2*resistivity*metal
        T = solve(load.ravel()).reshape(cells, -1)
        change, hot = np.abs(T[:, -1] - hot).max(), T[:, -1]
        if change < 1e-9:
            break
    x = (np.arange(cells) + 0.5)*step
    mixed = T @ flow/flow.sum()
    growth = (np.interp(at + half, x, mixed) - np.interp(at - half, x, mixed))/(2*half)
    return flow.sum()*growth/(WATER*np.interp(at, x, hot - mixed)), density*5e-6


def test_every_document_has_its_published_values(problems):
    assert sorted(problems.CASES) == NAMES
    for name in NAMES:                                  # a fine mesh changes the mesh only
        shipped, fine = problems.load(name), problems.load(name, fine=True)
        assert shipped != fine
        for document in (shipped, fine):
            document.pop("mesh")
            for component in document["geometry"]["components"].values():
                for feature in component["features"]:
                    feature.pop("element_size", None)
        assert shipped == fine


@pytest.mark.parametrize("name", [name for name in NAMES if name != "water_cooled_conductor"])
def test_published_values(name, problems):
    values = problems.solve(name, problems.load(name))
    assert values.keys() == problems.CASES[name][1].keys()
    for key, (published, unit, bound) in problems.CASES[name][1].items():
        off, limit = problems.difference(values[key], published, SHIPPED.get((name, key), bound))
        print(f"{name}, {key}: {values[key]:.6g} {unit}, published {published:g}, off by {off:.3g}")
        assert abs(off) <= limit, key


def test_the_water_cooled_conductor_gives_what_finite_volumes_give(problems):
    """Its Nusselt number is registered as not met against the 3.608 of a uniform heat flux: nickel carries heat along the
    duct. The same conductor solved by finite volumes gives 3.42, and that is what the document should give."""
    values = problems.solve("water_cooled_conductor", problems.load("water_cooled_conductor"))
    nusselt, current = duct()
    print(values, nusselt, current)
    assert values["Nusselt number"] == pytest.approx(nusselt, rel=0.03)
    assert values["current"] == pytest.approx(current, rel=0.02)


def test_the_finite_volumes_give_the_textbook_values_where_these_hold():
    """A long tube, and a long duct whose wall conducts badly and whose resistance does not change; then the two documents."""
    nusselt, hoop = tube(cells=640, length=64e-3, at=40e-3)
    assert nusselt == pytest.approx(4.364, rel=2e-3) and hoop == pytest.approx([420.42, -194.58], rel=2e-3)
    assert duct(cells=240, length=48e-3, at=32e-3, wall=0.01, rise=0.0)[0] == pytest.approx(3.608, rel=1e-2)
    nusselt, hoop = tube()
    assert nusselt == pytest.approx(4.314, abs=5e-3) and hoop == pytest.approx([418.3, -196.7], abs=0.5)
    assert duct()[0] == pytest.approx(3.426, abs=5e-3)
