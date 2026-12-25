# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cells too large for the waves of an acoustic result, or for the skin depth of an eddy-current one, are reported."""
import re
import warnings

import numpy as np
import pytest

from galerkin import _wave_cells
from galerkin._conductor_cells import ConductorLossWarning
from galerkin._wave_cells import AcousticCellsWarning, SkinDepthWarning, skin_cells
from galerkin.acoustics3d import NarrowDuct, solve_acoustic_modes_3d, solve_acoustic_pressure_3d
from galerkin.eddy_current3d import solve_eddy_current_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.porous_acoustics import JohnsonChampouxAllard
from galerkin.quadratic_mesh3d import QuadraticMesh3D

C, RHO, F = 343.0, 1.2, 1000.0
K = 2*np.pi*F/C


def duct(length, per_wavelength, gas=False):
    """One cell across; with ``gas`` the second half is another fluid."""
    count = round(length*F/C*per_wavelength)
    mesh = box_mesh(.02, .02, length, 1, 1, count)
    if gas:
        half = (mesh.nodes[mesh.tets].mean(axis=1)[:, 2] > length/2).astype(int)
        mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=half, region_names=["air", "gas"])
    return mesh


def solve(mesh, end=RHO*C, sound=C, **more):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve_acoustic_pressure_3d(mesh, frequency=F, mass_density=RHO, speed_of_sound=sound, outward_normal_velocity={"z0": -1.0},
                                            specific_acoustic_impedance=None if end is None else {"z1": end}, **more)
    return result, [str(w.message) for w in caught if issubclass(w.category, AcousticCellsWarning)]


def off(result, mesh, exact):
    p = np.asarray(result.acoustic_pressure)
    return np.linalg.norm(p - exact)/np.linalg.norm(exact)


@pytest.mark.parametrize("length, cells, warned", [(.5, 20, False), (1.0, 20, False), (1.0, 10, True), (1.0, 6, True), (5.0, 20, True)])
def test_the_estimate_is_the_error_of_a_travelling_wave(length, cells, warned):
    mesh = duct(length, cells)
    result, said = solve(mesh)
    true = off(result, mesh, RHO*C*np.exp(1j*K*mesh.nodes[:, 2]))
    assert result.wave_speed_error == pytest.approx(true, rel=.08) and result.largest_fluid_wave_speed_error == pytest.approx(result.wave_speed_error)
    assert len(said) == warned and all(f"about {100*result.wave_speed_error:.0f} % off" in s and "resonance" not in s for s in said)


def test_the_advised_cells_leave_what_the_warning_says():
    [said] = solve(duct(1.0, 10))[1]
    factor = float(re.search(r"Cells ([\d.]+) times as long", said).group(1))
    assert solve(duct(1.0, 10/factor))[0].wave_speed_error == pytest.approx(.05, abs=.005)


def test_near_a_resonance_the_drive_is_named():
    """A hard end at 3.53 wavelengths: the phase alone would be 0.09."""
    mesh = duct(1.21, 20)
    result, [said] = solve(mesh, end=None)
    exact = 1j*RHO*C*np.cos(K*(1.21 - mesh.nodes[:, 2]))/np.sin(K*1.21)
    assert result.wave_speed_error == pytest.approx(off(result, mesh, exact), rel=.05)
    assert "not usable" in said and "close to a resonance" in said and "0.39 % too high" in said


def test_two_fluids_ten_node_cells_and_a_narrow_duct():
    result, said = solve(duct(2.0, 20, gas=True), end=RHO*C/2, sound={"air": C, "gas": C/2})
    assert said and 0 < result.largest_fluid_wave_speed_error < result.wave_speed_error
    assert not solve(QuadraticMesh3D.from_mesh(duct(1.0, 10)))[1]
    narrow, _ = solve(duct(2.0, 20, gas=True), sound={"air": C, "gas": C}, narrow_regions={
        "gas": NarrowDuct(cross_section="circle", radius=1e-3, ambient_temperature=293.15, dynamic_viscosity=1.8e-5,
                          thermal_conductivity=.026, specific_heat_capacity=1005.0)})
    assert narrow.wave_speed_error < result.wave_speed_error


def test_a_layer_inside_the_mesh_is_judged_with_the_waves_on_both_sides():
    """A layer that lets the sound pass leaves the estimate of the duct without it."""
    mesh = duct(1.0, 10)
    count = round(F/C*10)
    faces = np.sort(mesh.tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    height = np.unique(mesh.nodes[:, 2])[count//2]
    faces = np.unique(faces[np.all(np.abs(mesh.nodes[faces][:, :, 2] - height) < 1e-9, axis=1)], axis=0)
    cut = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, interior_faces={"cloth": faces})
    plain, layered = solve(mesh), solve(cut, interior_impedances={"cloth": 1e-6*RHO*C})
    assert layered[0].node_origin is not None and len(layered[1]) == len(plain[1]) == 1
    assert layered[0].wave_speed_error == pytest.approx(plain[0].wave_speed_error, rel=1e-3)


def test_porous_cells_are_not_judged():
    mesh = duct(2.0, 20, gas=True)
    foam = JohnsonChampouxAllard(porosity=.97, airflow_resistivity=2e4, tortuosity=1.2, viscous_characteristic_length=1e-4,
                                 thermal_characteristic_length=2e-4, dynamic_viscosity=1.8e-5, thermal_conductivity=.026, specific_heat_capacity=1005.0,
                                 ambient_temperature=293.15)
    lined, _ = solve(mesh, porous_regions={"gas": foam})
    assert 0 < lined.wave_speed_error == lined.largest_fluid_wave_speed_error
    whole, said = solve(duct(2.0, 5, gas=True), porous_regions={"air": foam, "gas": foam})
    assert whole.wave_speed_error == 0 and not said


def test_without_a_factorization_the_path_is_judged():
    pytest.importorskip("pyamg")
    direct, _ = solve(duct(1.0, 10))
    result, [said] = solve(duct(1.0, 10), solver="gmres")
    assert direct.wave_speed_error < result.wave_speed_error < 3*direct.wave_speed_error and "leaves no factorization" in said


def test_modes():
    box = lambda n: box_mesh(1.0, .8, .6, *n)                                                       # noqa: E731
    given = dict(mass_density=RHO, speed_of_sound=C, mode_count=6)
    with pytest.warns(AcousticCellsWarning, match="the frequency of mode . .* is up to about .* from the speed of its waves alone"):
        solve_acoustic_modes_3d(box((4, 3, 3)), **given)
    with warnings.catch_warnings():
        warnings.simplefilter("error", AcousticCellsWarning)
        solve_acoustic_modes_3d(box((14, 11, 8)), **given)


def test_the_height_of_a_conductor_s_surface_cells(monkeypatch):
    """A bar inside air, cells 0.1 high; its faces on the outer boundary do not count."""
    mesh = box_mesh(1.0, 1.0, .2, 10, 10, 2)
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    bar = np.all(np.abs(centre[:, :2] - .5) < .2, axis=1)
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=bar.astype(int), region_names=["air", "bar"])
    omega = 2/(4e-7*np.pi*5.8e7*.05**2)                                                              # skin depth 0.05
    found = skin_cells(mesh, bar*5.8e7, np.ones(len(bar)), omega)
    assert list(found) == ["bar"] and found["bar"] == (pytest.approx(.1), pytest.approx(.05))
    with pytest.warns(SkinDepthWarning, match="'bar' are 2 skin depths high .* two meshes can agree and both be wrong"):
        _wave_cells.note_skin(mesh, bar*5.8e7, np.ones(len(bar)), omega, 1)
    assert _wave_cells.skin_message(skin_cells(mesh, bar*5.8e7, np.ones(len(bar)), omega/20)) is None
    assert skin_cells(mesh, np.zeros(len(bar)), np.ones(len(bar)), omega) == {}


def test_the_stated_error_of_a_thin_sheet_in_a_field_along_it():
    """The loss is too high by (1/n^2 + (l/d)^2)/2 with n cells through the thickness d and cells of length l along the current: the
    numbers of the page, against the closed form of the sheet at 0.4 skin depths. The skin depth rule says nothing; ``loss_excess`` does
    (test_conductor_cells.py)."""
    d, sigma, omega = 1e-3, 5.8e7, 2/(4e-7*np.pi*5.8e7*(1e-3/.4)**2)
    k, z = (1 + 1j)*.4/d, np.linspace(-d/2, d/2, 2001)
    edge = np.sinh(k*d/2) + k*np.cosh(k*d/2)*d                                                       # at the wall, d from the sheet
    for through, long in (1, .25), (2, .25), (4, .25), (2, 1.0):
        mesh = box_mesh(d, 2*long*d, 3*d, 2, 2, 3*through)
        height = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
        sheet = (height > d) & (height < 2*d)
        mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=sheet.astype(int), region_names=["air", "sheet"])
        exact = .5*sigma*omega**2*np.trapezoid(np.abs(np.sinh(k*z)/edge)**2, z)*2*long*d**2
        with warnings.catch_warnings(), pytest.warns(ConductorLossWarning, match="'sheet'"):
            warnings.filterwarnings("error", category=SkinDepthWarning)
            found = solve_eddy_current_3d(mesh, angular_frequency=omega, electrical_conductivity=sheet*sigma, flux_walls=("y0", "y1", "z0", "z1"),
                                          wall_vector_potential=lambda p: np.stack([0*p[:, 0], p[:, 2]/(1.5*d) - 1 + 0j, 0*p[:, 0]], axis=1))
        assert found.dissipated_power[-1]/exact - 1 == pytest.approx((1/through**2 + long**2)/2, rel=.05)
