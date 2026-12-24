# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``WavelengthWarning`` of the explicit solve: a pulse on one end of a bar (nu = 0) against 1D waves, 2 sigma / (rho c) at the far end."""
import math
import warnings

import numpy as np
import pytest

from galerkin import _wave_resolution as wr
from galerkin.explicit_dynamics3d import WavelengthWarning, solve_explicit_dynamics_3d
from galerkin.mesh3d import Mesh3D, box_mesh

CELLS = 60


def pulse(length):
    """A smooth pulse that takes ``length`` s."""
    return lambda t: 0.5 - 0.5*math.cos(2*math.pi*t/length) if 0 < t < length else 0.0


def bar(history, end, slow=1.0, scale=1.0, drive="traction"):
    """(the far end's largest speed over that of the drive's largest value in one material, the wavelength warnings). Cells, wave speed
    and density are 1; ``slow``: the wave speed of the second half; scale: of all lengths, at the same times."""
    mesh = box_mesh(CELLS*scale, scale, scale, CELLS, 1, 1)
    half = mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > CELLS*scale/2
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=half.astype(int), region_names=["a", "b"], tagged_faces=mesh.tagged_faces)
    near, far = (np.isclose(mesh.nodes[:, 0], x) for x in (0.0, CELLS*scale))
    small = 1e-4*scale
    if drive == "traction":
        given = dict(traction={"x0": lambda x, t: np.tile([small*scale*history(t), 0.0, 0.0], (len(x), 1))})
    else:
        given = dict(prescribed_velocity={(int(k), 0): lambda t: small*history(t) for k in np.flatnonzero(near)})
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_explicit_dynamics_3d(mesh, youngs_modulus={"a": scale**2, "b": (slow*scale)**2}, poisson_ratio=0.0, mass_density=1.0,
                                       time=np.linspace(0.0, end, 301), **given)
    return r.velocity[:, far, 0].mean(axis=1).max()/(2*small), [str(w.message) for w in caught if w.category is WavelengthWarning]


@pytest.mark.parametrize("drive", ["traction", "velocity"])
def test_a_short_pulse_is_reported_and_a_long_one_is_not(drive):
    peak, said = bar(pulse(5.0), 80.0, drive=drive)
    assert peak < 0.75 and len(said) == 1 and drive in said[0]
    peak, said = bar(pulse(20.0), 95.0, drive=drive)
    assert peak == pytest.approx(1.0, abs=0.03) and not said


def test_a_pulse_that_becomes_short_in_a_slower_material_is_reported():
    exact = 2/(1 + 0.4)
    peak, said = bar(pulse(12.0), 130.0, slow=0.4)
    assert peak < 0.85*exact and len(said) == 1
    assert not bar(pulse(12.0), 90.0)[1]


def test_the_verdict_does_not_depend_on_the_length_unit():
    assert bar(pulse(5.0), 80.0, scale=1e-3)[1] and not bar(pulse(20.0), 95.0, scale=1e-3)[1]


@pytest.mark.parametrize("history", [lambda t: 1.0, lambda t: min(t/100.0, 1.0), lambda t: math.sin(t/60.0)],
                         ids=["sudden", "slow", "low"])
def test_a_steady_or_slow_load_is_not_reported(history):
    assert not bar(history, 200.0)[1]


def test_one_value_for_the_whole_mesh_is_one_per_tetrahedron():
    mesh = box_mesh(4.0, 1.0, 1.0, 4, 1, 1)
    whole = np.full(len(mesh.tets), 1/6)
    one = wr.region_waves(mesh.nodes, mesh.tets, whole, 0, 4.0, 2.25, [1.0])
    assert np.array_equal(one, wr.region_waves(mesh.nodes, mesh.tets, whole, 0*whole, 4.0 + 0*whole, 2.25 + 0*whole, 1.0 + 0*whole))
    assert one[:, 0] == pytest.approx([2.0, 1.5, 1.0, 4.0])


def test_a_mesh_without_regions_runs():
    """And a steady load in a run shorter than the way through one element says nothing."""
    box = box_mesh(8.0, 1.0, 1.0, 8, 1, 1)
    mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces)
    assert mesh.regions is None
    with warnings.catch_warnings():
        warnings.simplefilter("error", WavelengthWarning)
        solve_explicit_dynamics_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.0, mass_density=1.0, time=[0.0, 0.5],
                                   traction={"x0": (1e-4, 0.0, 0.0)})


def test_the_middle_frequency():
    step = 1e-3
    t = np.arange(0.0, 1.0, step)[:, None]
    assert wr.middle_frequency(np.sin(2*np.pi*50*t), step) == pytest.approx(50.0, rel=0.02)
    assert wr.middle_frequency(np.ones_like(t), step) < 0.3
    assert wr.middle_frequency(np.zeros_like(t), step) == 0.0
    # half of the energy of a square pulse of length T lies below 0.2 / T or so
    assert wr.middle_frequency((t < 0.1)*1.0, step) == pytest.approx(2.2, rel=0.2)


def test_the_phase_lag_is_that_of_the_lumped_bar():
    """omega = 2 c/h sin(k h/2) for 1D linear elements with a lumped mass."""
    k, h, way = 0.4, 1.0, 100.0
    omega = 2*math.sin(k*h/2)/h
    exact = way*(k - omega)
    assert wr.phase_lag(k/(2*math.pi), np.array([1.0]), np.array([h]), np.array([way]))[0] == pytest.approx(exact, rel=0.02)


def sent(direction, drive="traction", length=7.0):
    """The wavelength warnings of a block of 12 x 4 x 4 unit cells (E = rho = 1, nu = 0.3), a pulse on its face x0 along ``direction``."""
    mesh = box_mesh(12.0, 4.0, 4.0, 12, 4, 4)
    d, history = 1e-5*np.asarray(direction, dtype=float), pulse(length)
    near = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    held = {(int(k), c): 0.0 for k in near for c in range(3)}
    given = {
        "traction": lambda: dict(traction={"x0": lambda x, t: np.tile(history(t)*d, (len(x), 1))}),
        "velocity": lambda: dict(prescribed_velocity={(int(k), c): lambda t, c=c: history(t)*d[c] for k in near for c in range(3)}),
        "body force": lambda: dict(prescribed_displacement=held, body_force_density=lambda x, t: np.tile(history(t)*d, (len(x), 1))),
    }[drive]()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve_explicit_dynamics_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0, time=[0.0, 15.0, 30.0], **given)
    return [str(w.message) for w in caught if w.category is WavelengthWarning]


@pytest.mark.parametrize("drive", ["traction", "velocity"])
def test_a_drive_along_its_face_is_judged_by_the_shear_speed(drive):
    """The shear speed is 0.62 of the bar speed: the same pulse is that much shorter, and falls behind 4.2 times as much."""
    aside = sent((0, 1, 0), drive)
    assert len(aside) == 1 and "shear wave" in aside[0]
    assert not sent((1, 0, 0), drive)


def test_a_slanted_drive_is_judged_by_the_shear_speed_and_an_almost_normal_one_is_not():
    assert sent((1, 1, 0)) and sent((1, 0.4, 0))                # 45 and 22 degrees from the normal
    assert not sent((1, 0.2, 0))                                # 11 degrees: 4 % of its square


def test_the_part_along_faces():
    """Of the corner of a box the faces x0 and y0 have equal areas here, so a vector along x is half along them."""
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    faces = wr.exterior_faces(mesh.tets)
    assert len(faces) == 12
    x0 = faces[np.isclose(mesh.nodes[faces][:, :, 0], 0.0).all(axis=1)]
    part = wr.along(mesh.nodes, x0)
    on = np.unique(x0)
    assert np.allclose(part[on], np.diag([0.0, 1.0, 1.0])) and not part[np.setdiff1d(np.arange(8), on)].any()


@pytest.mark.parametrize("steady", [1.0, 3.0])
def test_a_short_pulse_on_a_steady_load_is_reported(steady):
    """The load comes on slowly, over 40 cells. The pulse alone keeps 0.7 of its height, and does so on the steady load."""
    def history(t):
        return steady*min(t/40.0, 1.0) + pulse(5.0)(t - 45.0)
    peak, said = bar(history, 130.0)
    assert 1 + steady - 0.45 < peak < 1 + steady - 0.2 and len(said) == 1 and "a pulse or vibration on its history" in said[0]
    assert not bar(lambda t: steady*min(t/40.0, 1.0) + pulse(24.0)(t - 45.0), 150.0)[1]


def test_what_stands_on_a_history():
    t = np.arange(4000.0)[:, None]
    ramp = np.minimum(t/1000, 1.0)
    bump = np.where(np.abs(t - 2000) < 50, 0.5 + 0.5*np.cos(np.pi*(t - 2000)/50), 0.0)
    assert not wr.pulses(ramp) and not wr.pulses(np.ones_like(t)) and not wr.pulses(np.zeros_like(t))
    part, share = wr.pulses(ramp + bump)[-1]
    assert share == pytest.approx(0.5, abs=0.05) and np.abs(part - bump).max() < 0.1
    vibration = 0.5*np.sin(2*np.pi*t/80)
    for part, share in wr.pulses(4 + vibration)[-1:]:
        assert share == pytest.approx(1/9, rel=0.1) and wr.middle_frequency(part, 1.0) == pytest.approx(1/80, rel=0.05)


def test_a_body_force_counts_by_the_velocity_it_gives_and_only_where_a_face_is_held():
    """A pulse on the whole body at once sends a front as long as the pulse, which then stays, from the held face; a fast vibration a short
    wave. Without a held face it moves the body as a whole."""
    def said(history, held=True, comp=0):
        mesh = box_mesh(40.0, 1.0, 1.0, 40, 1, 1)
        near = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
        d = 1e-6*np.eye(3)[comp]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            solve_explicit_dynamics_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.0, mass_density=1.0, time=[0.0, 40.0, 80.0],
                                       body_force_density=lambda x, t: np.tile(history(t)*d, (len(x), 1)),
                                       prescribed_displacement={(int(k), 0): 0.0 for k in near} if held else None)
        return [w for w in caught if w.category is WavelengthWarning]
    assert not said(pulse(6.0)) and not said(lambda t: 1.0)
    assert said(lambda t: math.sin(2*math.pi*t/5.0))
    assert not said(lambda t: math.sin(2*math.pi*t/5.0), held=False) and not said(lambda t: math.sin(2*math.pi*t/5.0), comp=1)
