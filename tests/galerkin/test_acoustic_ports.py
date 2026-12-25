# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.acoustic_ports: outgoing modes of straight ducts, expansion chambers against the values of a separate mode-matching code, ports close to a change of section,
degenerate modes, power and reciprocity. The thresholds were fixed before the code (P1 to P8); the cases judged there on finer meshes are repeated here on coarser ones."""
from pathlib import Path
import re
import sys
import warnings

import numpy as np
import pytest
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_support"))
import duct_meshes as D  # noqa: E402

from galerkin import acoustic_ports  # noqa: E402
from galerkin.acoustic_ports import PortCutOnWarning, solve_acoustic_ports_3d  # noqa: E402
from galerkin.acoustics3d import AcousticCellsWarning, DrivenSystem, NarrowDuct  # noqa: E402
from galerkin.mesh3d import Mesh3D  # noqa: E402
from galerkin.porous_acoustics import DelanyBazleyMiki, JohnsonChampouxAllard, MovingFrame  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402

RHO, C = 1.2, 340.0
FOAM = DelanyBazleyMiki(airflow_resistivity=8000.0)


def solve(mesh, f, **more):
    return solve_acoustic_ports_3d(mesh, frequency=f, mass_density=RHO, speed_of_sound=C, ports=("a", "b"), **more)


def at_the_steps(r, i, pipes):
    """S of frequency i for planes moved inwards by ``pipes`` (at a, at b), the travelling modes only."""
    S = r.scattering_matrix[i]
    on = np.flatnonzero(~np.isnan(np.diag(S).real))
    k = 2 * np.pi / C * np.sqrt(r.frequency[i] ** 2 - r.cut_on_frequency[on] ** 2)
    turn = np.exp(-1j * k * np.array(pipes)[r.mode_port[on]])
    return S[np.ix_(on, on)] * turn[:, None] * turn


# -- P1: straight ducts ----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("shape, kappa, modes", [("rectangle", np.pi / 0.11, 1), ("rectangle", np.pi * np.hypot(1 / 0.11, 1 / 0.07), 1), ("round", 1.841184 / 0.05, 2)])
def test_p1_an_outgoing_mode_leaves(shape, kappa, modes):
    """1.02, 1.05 and 1.2 times above the cut-on: what comes back, what gets through, and its phase."""
    length = 0.10
    mesh = D.duct(length, 0.11, 0.07, (8, 9, 6)) if shape == "rectangle" else D.duct(length, 0, 0, (8, 8, 8), section=D.disc(0.05 * np.sqrt(1 + np.pi ** 2 / 6 * 4 / 32 ** 2)))
    ratio = np.array((1.02, 1.05, 1.2))
    r = solve(mesh, ratio * kappa * C / 2 / np.pi)
    here = np.flatnonzero((r.mode_port == 0) & (np.abs(r.cut_on_frequency * 2 * np.pi / C / kappa - 1) < 5e-3))
    assert len(here) == modes and len(set(r.mode_group[here])) == 1
    for i, (back, phase) in enumerate(((1e-2, 5e-2), (5e-3, 2e-2), (2e-3, 1e-2))):
        S, half = r.scattering_matrix[i], len(r.mode_port) // 2
        for n in here:
            assert abs(S[n, n]) <= back and abs(abs(S[half + n, n]) - 1) <= 1e-2
            assert abs(np.angle(S[half + n, n] * np.exp(-1j * kappa * np.sqrt(ratio[i] ** 2 - 1) * length))) <= phase
    assert np.nanmax(np.abs(r.power_balance_error)) <= 1e-8


def test_p1n_a_mode_below_its_cut_on_dies_out():
    """Driven at one port in the shape of (1,0) at 0.98 of its cut-on: exp(-|k_n| L) of it reaches the other."""
    length, kappa = 0.10, np.pi / 0.11
    omega = 0.98 * kappa * C
    system = DrivenSystem(D.duct(length, 0.11, 0.07, (8, 9, 6)), frequency=omega / 2 / np.pi, mass_density=RHO, speed_of_sound=C)
    one, two = ports = [acoustic_ports._Port(tag, system) for tag in "ab"]
    k = one.along(omega)
    assert k[1].real == 0 and k[1].imag > 0
    block = sum(sp.coo_matrix((((p.weighted * (1j * p.along(omega) / RHO)) @ p.weighted.T).ravel(), (np.repeat(p.nodes, len(p.nodes)), np.tile(p.nodes, len(p.nodes)))),
                              shape=(len(system.nodes),) * 2).tocsr() for p in ports)
    load = np.zeros((len(system.nodes), 1), dtype=complex)
    load[one.nodes, 0] = -2j * k[1] / RHO * one.weighted[:, 1]
    p = system.solve(block, np.concatenate([one.nodes, two.nodes]), load)[:, 0]
    assert abs(two.weighted[:, 1] @ p[two.nodes]) == pytest.approx(np.exp(-np.sqrt(kappa ** 2 - (omega / C) ** 2) * length), rel=5e-3)


def test_p1d_a_nearly_square_port():
    """Sides 0.1 and 0.10005 m: each mode keeps its own cut-on, and between the two only one travels, with a warning at both ports."""
    mesh = D.duct(0.05, 0.10005, 0.10, (4, 6, 6))
    r = solve(mesh, 1.02 * C / 2 / 0.10)
    assert r.cut_on_frequency[1:3] == pytest.approx((C / 2 / 0.10005, C / 2 / 0.10), rel=1e-4) and list(r.mode_group[:3]) == [0, 1, 1]
    with pytest.warns(PortCutOnWarning, match="may be counted on the wrong side") as caught:
        r = solve(mesh, np.mean(r.cut_on_frequency[1:3]))
    assert len(caught) == 2 and len(r.mode_port) == 4 and Path(caught[0].filename) == Path(__file__)


# -- P2, P3, P5: chambers, against mode matching --------------------------------------------------------------------------------

#: S_aa, S_ba, S_bb of the plane wave at the planes of the steps, by a separate mode-matching code, converged to 4e-4 or better
QUARTER = {700.0: (-0.77301 - 0.51411j, -0.20583 + 0.30948j, -0.77301 - 0.51411j), 1300.0: (-0.84282 - 0.49747j, 0.10438 - 0.17685j, -0.84282 - 0.49747j),
           3200.0: (-0.17511 - 0.47707j, 0.80850 - 0.29677j, -0.17511 - 0.47707j)}
OFFSET = dict(section=(0.16, 0.10), length=0.18, inlet=(0.02, 0.03, 0.05, 0.04), outlet=(0.09, 0.02, 0.04, 0.06), h=0.008, top=0.03)


def test_p3_a_concentric_chamber():
    """A quarter of a square chamber of 0.12 m and 0.2 m length between pipes of 40 mm."""
    mesh = D.chamber((0.06, 0.06), 0.20, (0, 0, 0.02, 0.02), (0, 0, 0.02, 0.02), (0.03, 0.03), 0.004, 0.012)
    r = solve(mesh, list(QUARTER))
    for i, (aa, ba, bb) in enumerate(QUARTER.values()):
        np.testing.assert_allclose(at_the_steps(r, i, (0.03, 0.03)), [[aa, ba], [ba, bb]], atol=1e-2)
    loss = r.transmission_loss("a", "b")
    assert loss == pytest.approx([-20 * np.log10(abs(ba)) for _, ba, _ in QUARTER.values()], abs=0.1)
    assert r.transmission_loss("b", "a") == pytest.approx(loss, abs=1e-6)


@pytest.mark.parametrize("pipes, f, known, foam", [
    ((0.03, 0.03), 700.0, (-0.78544 - 0.50986j, -0.19759 + 0.28999j, -0.76188 - 0.54443j), None),
    ((0.0, 0.0), 637.5, (-0.84938 - 0.42775j, -0.14318 + 0.27400j, -0.83618 - 0.45302j), None),
    ((0.03, 0.03), 700.0, (-0.73562 - 0.48953j, -0.25336 + 0.24863j, -0.60885 - 0.52007j), 0.13)], ids=["p3 offset", "p2c ports in the end walls", "p5 lined"])
def test_p2c_p3_p5_an_offset_chamber(pipes, f, known, foam):
    """The lining is 30 mm of a given equivalent fluid. A port in an end wall has all of the step's near field on it."""
    class Given(DelanyBazleyMiki):
        def effective_fluid(self, **_):
            return 1.75 + 0.95j, 1.12e5 - 1.9e4j
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = solve(D.chamber(**OFFSET, pipes=pipes, foam=foam), f, **({"porous_regions": {"foam": Given(airflow_resistivity=5000.0)}} if foam else {}))
    aa, ba, bb = known
    np.testing.assert_allclose(at_the_steps(r, 0, pipes), [[aa, ba], [ba, bb]], atol=1e-2)
    assert np.nanmax(np.abs(r.power_balance_error)) <= 1e-8 and (r.absorbed_power_fraction[0, 0] > 0.05) == bool(foam)


def test_p2_a_port_in_the_near_field():
    """At 2450 Hz the field on port a, 5 mm behind the step, is mostly one that does not travel. The port moved out by 30 mm gives the same S."""
    result = []
    for pipe in (0.005, 0.035):
        r = solve(D.chamber(**{**OFFSET, "h": 0.01, "top": 0.035}, pipes=(pipe, pipe)), 2450.0, incident=("b", 0))
        result.append(at_the_steps(r, 0, (pipe, pipe)))
    assert np.abs(result[0] - result[1]).max() <= 5e-3


# -- P4, P6, P7 -------------------------------------------------------------------------------------------------------------------

def bent_duct(shape, turn, seed=0):
    """A round or square duct with a notch that couples its modes, turned about its axis, its nodes renumbered."""
    length, onto = 0.12, D.disc(0.05) if shape == "round" else lambda p: 0.05 * p
    linear = D.duct(length, 0, 0, (6, 6, 6), order=1, section=onto)
    x = linear.nodes[linear.tets].mean(axis=1)
    used, tets = np.unique(linear.tets[~((x[:, 0] > 0.04) & (x[:, 0] < 0.08) & (x[:, 1] > 0.01) & (x[:, 2] > -0.02))], return_inverse=True)
    nodes, tets = linear.nodes[used], tets.reshape(-1, 4)
    c, s = np.cos(turn), np.sin(turn)
    nodes = np.column_stack([nodes[:, 0], nodes[:, 1:] @ np.array([[c, s], [-s, c]])])
    if seed:
        new = np.random.default_rng(seed).permutation(len(nodes))
        nodes, tets = nodes[np.argsort(new)], new[tets][::-1].copy()
    return QuadraticMesh3D(D.tagged(nodes, tets, a=lambda c: c[:, 0] < 1e-9, b=lambda c: c[:, 0] > length - 1e-9))


@pytest.mark.parametrize("shape, cut_on", [("round", 1.841184 / 0.05), ("square", np.pi / 0.1)])
def test_p4_pairs_of_equal_modes(shape, cut_on):
    f, turn = 1.3 * cut_on * C / 2 / np.pi, np.radians(17)
    S = []
    for mesh in (bent_duct(shape, 0.0), bent_duct(shape, turn, 1), bent_duct(shape, 0.0, 2)):
        r = solve(mesh, f)
        assert list(r.mode_group) == [0, 1, 1, 0, 1, 1]
        S.append(r.scattering_matrix[0])
    group = np.array([0, 1, 1, 2, 3, 3])
    power = [np.array([[(np.abs(s[np.ix_(group == i, group == j)]) ** 2).sum() for j in range(4)] for i in range(4)]) for s in S]
    np.testing.assert_allclose(power[1], power[0], atol=1e-3)
    np.testing.assert_allclose(S[2], S[0], atol=1e-10)
    # the pair is laid along the axes y and z: cos and sin of a round section follow the turn, those of a square by the slope along y
    angle = turn if shape == "round" else np.arctan(8 / np.pi ** 2 * np.tan(2 * turn)) / 2
    one = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
    change = np.eye(6)
    change[1:3, 1:3] = change[4:, 4:] = one
    assert min(np.abs(t @ S[1] @ t.T - S[0]).max() for t in (change, change.T)) <= 1e-2


@pytest.mark.parametrize("order", [1, 2])
def test_p6_p7_power_and_reciprocity(order):
    """Ports of different size, up to four modes; without loss, with foam, and with foam behind a cloth."""
    mesh = D.chamber((0.12, 0.09), 0.10, (0.01, 0.02, 0.05, 0.04), (0.06, 0.03, 0.04, 0.05), (0.02, 0.02), 0.012, 0.03, order=order, foam=0.10)
    taken = []
    for more in ({}, {"porous_regions": {"foam": FOAM}}, {"porous_regions": {"foam": FOAM}, "interior_impedances": {"cloth": 300 - 40j}}):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = solve(mesh, [900.0, 4000.0], **more)
        S = r.scattering_matrix
        assert [int((~np.isnan(np.diag(s).real)).sum()) for s in S] == [2, 4]
        assert np.nanmax(np.abs(S - S.transpose(0, 2, 1))) <= 1e-8 and np.nanmax(np.abs(r.power_balance_error)) <= 1e-8
        taken.append(r.absorbed_power_fraction[0, 0])
    assert taken[0] == 0 < taken[1] < taken[2]


def test_the_documented_basis_and_sign_of_the_modes(monkeypatch):
    """A pair with equal slopes, cos and sin of two angles in a round section, is laid so that the first has the whole value on the +y axis and the second none; every mode is
    positive at the far point of the port towards y and 0.618 z. Both ports of a duct have the same."""
    monkeypatch.setattr(acoustic_ports, "ALIKE", 2e-2)                     # the coarse section splits the pair by more than 1e-3
    for turn in (0.0, np.radians(17)):
        mesh = D.duct(0.02, 0, 0, (1, 8, 8), section=D.disc(0.05, turn))
        system = DrivenSystem(mesh, frequency=1000.0, mass_density=RHO, speed_of_sound=C)
        shapes = []
        for tag in "ab":
            port = acoustic_ports._Port(tag, system)
            y, z = port.points[:, 1], port.points[:, 2]
            far = np.argmax(np.round((y + 0.618 * z) / 0.1, 9))
            assert np.all(port.shape[far, :8] >= 0) and np.allclose(port.first, (0, 1, 0)) and np.allclose(port.second, (0, 0, 1))
            assert list(port.group[:6]) == [0, 1, 1, 2, 2, 3]
            on = port._at(np.array([port.points[0, 0], 0.045, 0.0])) @ port.shape
            assert abs(on[1]) > 20 * abs(on[2]) and abs(on[3]) > 1e3 * abs(on[4])
            order = np.lexsort((np.round(z, 9), np.round(y, 9)))
            shapes.append(port.shape[order, :6])
        np.testing.assert_allclose(shapes[0], shapes[1], atol=1e-6 * np.abs(shapes[0]).max())


# -- the result, refusals, the pages -----------------------------------------------------------------------------------------------

def test_the_field_and_the_modes_of_the_result():
    mesh = D.duct(0.10, 0.11, 0.07, (6, 6, 4))
    r = solve(mesh, [800.0, 1700.0], incident=("a", 0))
    x = np.asarray(mesh.nodes)[:, 0]
    for p, f in zip(r.acoustic_pressure, r.frequency):
        assert np.abs(p - np.exp(2j * np.pi * f / C * x)).max() <= 5e-3
    assert r.mode("b", 1) == 3 and list(r.mode_number) == [0, 1, 0, 1] and r.port_names == ("a", "b") and np.all(r.wave_speed_error < 0.01)
    assert np.isnan(r.scattering_matrix[0, 1]).all() and np.isnan(r.transmission_loss("a", "b", 1)[0]) and r.transmission_loss("a", "b", 1)[1] == pytest.approx(0, abs=1e-6)
    with pytest.raises(ValueError, match="unknown port 'c'"):
        r.mode("c")
    with pytest.raises(ValueError, match="does not travel at any"):
        r.mode("a", 2)
    assert solve(mesh, 800.0).acoustic_pressure is None
    with pytest.warns(UserWarning, match="the cells are too large for the waves"):
        assert solve(D.duct(0.30, 0.11, 0.07, (2, 2, 2)), 1500.0).wave_speed_error[0] > 0.1


def test_the_documented_example_runs(capsys):
    """The code of both pages is the same. The losses are those of test_p3 within 0.1 dB."""
    root, page = Path(__file__).resolve().parents[2] / "docs", "packages/galerkin/acoustic_ports.md"
    code, korean = (re.search(r"```python\n(.*?)```", (at / page).read_text(encoding="utf-8"), re.S).group(1) for at in (root, root / "locales/ko/pages"))
    assert code == korean
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        exec(code, {})
    printed = [float(v) for v in re.findall(r"([\d.]+) dB$", capsys.readouterr().out, re.M)]
    assert printed == pytest.approx([-20 * np.log10(abs(ba)) for _, ba, _ in QUARTER.values()], abs=0.1)


def test_cells_that_spoil_the_phase_are_reported():
    """An estimate of 0.03 is enough for the warning here, for 0.1 elsewhere: the scattering matrix holds the phase."""
    with pytest.warns(AcousticCellsWarning) as caught:
        r = solve(D.duct(0.30, 0.11, 0.07, (4, 3, 2)), 1500.0)
    assert 0.03 < r.wave_speed_error[0] < 0.1 and "leave about 1.5 %" in str(caught[0].message)


def test_what_is_refused(monkeypatch):
    mesh = D.duct(0.10, 0.11, 0.07, (4, 6, 4))
    linear, f = mesh.linear_mesh, 1000.0

    def other(nodes=linear.nodes, order=2, regions=None, **tags):
        new = Mesh3D(nodes, linear.tets.copy(), tagged_faces={**{k: v for k, v in linear.tagged_faces.items() if k not in tags}, **tags}, **({} if regions is None else
                     {"regions": regions, "region_names": ["gas", "foam"]}))
        return QuadraticMesh3D(new) if order == 2 else new
    middle = linear.nodes[linear.tets].mean(axis=1)
    end, half = (middle[:, 0] > 0.07).astype(int), (middle[:, 1] > 0.055).astype(int)
    x, y, z = linear.nodes.T
    bulge = np.column_stack([x + 0.01 * (x / 0.10) ** 4 * np.sin(np.pi * y / 0.11), y, z])
    cone = np.column_stack([x, y * (1 + 0.5 * x / 0.10), z])
    slant = np.column_stack([x + 0.2 * (x / 0.10) * y, y, z])
    faces, wall = np.asarray(linear.tagged_faces["b"]), np.asarray(linear.tagged_faces["wall"])
    at = linear.nodes[faces].mean(axis=1)[:, 1]
    apart = {"b": faces[(at < 0.035) | (at > 0.075)], "wall": np.concatenate([wall, faces[(at > 0.035) & (at < 0.075)]])}
    side = np.abs(linear.nodes[wall].mean(axis=1)[:, 1]) < 1e-9
    lined = other(side=wall[side], wall=wall[~side])
    cut_on = solve(mesh, 1700.0).cut_on_frequency[1]
    frame = MovingFrame(absorber=JohnsonChampouxAllard(porosity=0.99, airflow_resistivity=1e4, tortuosity=1.0, viscous_characteristic_length=1e-4,
                                                       thermal_characteristic_length=2e-4, dynamic_viscosity=1.8e-5, thermal_conductivity=0.026,
                                                       specific_heat_capacity=1006.0, ambient_temperature=293.0), frame_mass_density=30.0, frame_youngs_modulus=1e5, poisson_ratio=0.3, mechanical_loss_factor=0.1)
    for call, words in (
            (lambda: solve(other(bulge), f), "'b' is not flat"), (lambda: solve(other(**apart), f), "in several pieces"),
            (lambda: solve(other(cone), f), "degrees off the direction of the duct"), (lambda: solve(other(slant), f), "degrees off the direction of the duct"),
            (lambda: solve(other(regions=end), f, porous_regions={"foam": FOAM}), "touches the absorber 'foam'"),
            (lambda: solve(other(regions=end), f, narrow_regions={"foam": NarrowDuct(cross_section="slit", gap=1e-3, dynamic_viscosity=1.8e-5, thermal_conductivity=0.026,
                                                                                                    specific_heat_capacity=1006.0, ambient_temperature=293.0)}), "touches the narrow region 'foam'"),
            (lambda: solve_acoustic_ports_3d(other(regions=half), frequency=f, mass_density={"gas": 1.2, "foam": 1.3}, speed_of_sound=C, ports=("a", "b")), "more than one gas"),
            (lambda: solve(lined, f, specific_acoustic_impedance={"side": 800.0}), "meets the face 'side', which has an impedance"),
            (lambda: solve(mesh, f, specific_acoustic_impedance={"b": 400.0}), "'b' has a specific_acoustic_impedance as well"),
            (lambda: solve(other(regions=end), f, porous_regions={"foam": frame}), "MovingFrame is not covered"),
            (lambda: solve(mesh, cut_on * (1 + 1e-8)), "is the cut-on of mode 1"), (lambda: solve(mesh, f, incident=("a", 1)), "does not travel"),
            (lambda: solve(mesh, f, incident="a"), "incident must be"), (lambda: solve(mesh, -1.0), "positive number"),
            (lambda: solve_acoustic_ports_3d(mesh, frequency=f, mass_density=RHO, speed_of_sound=C, ports=("a", "a")), "different names"),
            (lambda: solve_acoustic_ports_3d(mesh, frequency=f, mass_density=RHO, speed_of_sound=C, ports=("a", "c")), "unknown or empty")):
        with pytest.raises(ValueError, match=words):
            call()
    monkeypatch.setattr(acoustic_ports, "MOST_NODES", 100)
    with pytest.raises(ValueError, match="more than the 100 that their dense blocks allow"):
        solve(mesh, f)
