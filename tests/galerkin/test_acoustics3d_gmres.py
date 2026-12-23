# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.acoustics3d.solve_acoustic_pressure_3d with solver="gmres" (registered before the code).

A1: the relative 2-norm difference to the direct solve is at most 1e-8 on a tube with an impedance end (P1, P2), a
rigid box 1 x 0.7 x 0.5 driven by a velocity patch at 0.8 of its first mode and between modes 5 and 6 (P1, P2), the
room R (2 x 1.5 x 1, velocity patch on x0, Z = 2 rho c on z1) at 2 wavelengths across x (P1, P2), and the PML case of
test_acoustics3d_pml_monopole.py at its smallest level (P1; and P2, registered with the P2 two-level cycle). P2 runs
use the two-level cycle; test_p2_two_level_cycle_needs_fewer_iterations checks its effect against the single V-cycle. A5: without the shift (P = K - omega^2 M - i omega B_Z) the
room R at 3 wavelengths and 16 elements per wavelength needs at least 2 times the iterations (it is run with a cap of
2 times the shifted count minus one, so not converging shows it).
A6: a rigid closed box driven within 1e-6 relative of a discrete eigenfrequency is refused with a ValueError. The
mesh dependence (A2), frequency dependence (A3) and size (A4) are study runs.
"""
import numpy as np
import pytest

import test_acoustics3d_pml_monopole as pml_cases
from galerkin import _acoustics3d_iterative as iterative
from galerkin import _amg
from galerkin.acoustics3d import solve_acoustic_modes_3d, solve_acoustic_pressure_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

pytest.importorskip("pyamg")

RHO, C = 1.2, 343.0


def _patched(base, tag, y, z):
    """``base`` with the faces of ``tag`` whose centroids lie in y x z moved to the new tag "patch"."""
    faces = dict(base.tagged_faces)
    group = np.asarray(faces[tag])
    centre = base.nodes[group].mean(axis=1)
    inside = (centre[:, 1] >= y[0]) & (centre[:, 1] <= y[1]) & (centre[:, 2] >= z[0]) & (centre[:, 2] <= z[1])
    faces["patch"], faces[tag] = group[inside], group[~inside]
    return Mesh3D(base.nodes, base.tets, regions=base.regions, region_names=base.region_names, tagged_faces=faces)


def _space(mesh, order):
    return mesh if order == 1 else QuadraticMesh3D.from_mesh(mesh)


def tube(order):
    n = 24 if order == 1 else 12
    return _space(box_mesh(1.2, 0.3, 0.2, n, n//4, n//6), order), dict(
        frequency=1000.0, mass_density=RHO, speed_of_sound=C, outward_normal_velocity={"x0": 1.0},
        specific_acoustic_impedance={"x1": RHO*C})


def rigid_box(order, frequency):
    n = 20 if order == 1 else 10
    mesh = _patched(box_mesh(1.0, 0.7, 0.5, n, round(0.7*n), n//2), "x0", (0.2, 0.5), (0.1, 0.4))
    return _space(mesh, order), dict(frequency=frequency, mass_density=RHO, speed_of_sound=C,
                                     outward_normal_velocity={"patch": 1.0})


def room(order, waves, epw):
    lam = 2.0/waves
    nx = int(round(2.0/(lam/epw)))
    mesh = _patched(box_mesh(2.0, 1.5, 1.0, nx, round(0.75*nx), round(0.5*nx)), "x0", (0.6, 0.9), (0.35, 0.65))
    return _space(mesh, order), dict(frequency=C/lam, mass_density=RHO, speed_of_sound=C,
                                     outward_normal_velocity={"patch": 1.0}, specific_acoustic_impedance={"z1": 2*RHO*C})


def pml(order=1):
    return _space(pml_cases.pml_mesh(1), order), dict(frequency=pml_cases.OMEGA/(2*np.pi), mass_density=pml_cases.RHO,
                                       speed_of_sound=pml_cases.C, prescribed_acoustic_pressure={"source": 1.0},
                                       pml=pml_cases.pml_box())


F1 = C/2.0                                                    # first rigid-box mode, (1, 0, 0)
CASES = {"tube P1": lambda: tube(1), "tube P2": lambda: tube(2),
         "box 0.8 f1 P1": lambda: rigid_box(1, 0.8*F1), "box 0.8 f1 P2": lambda: rigid_box(2, 0.8*F1),
         "box modes 5-6 P1": lambda: rigid_box(1, 363.0), "box modes 5-6 P2": lambda: rigid_box(2, 363.0),
         "room 2 waves P1": lambda: room(1, 2, 8), "room 2 waves P2": lambda: room(2, 2, 4),
         "PML monopole m1": pml, "PML monopole m1 P2": lambda: pml(2)}


@pytest.mark.parametrize("name", list(CASES))
def test_a1_agreement_with_the_direct_solve(name, record_property):
    mesh, kwargs = CASES[name]()
    direct = solve_acoustic_pressure_3d(mesh, **kwargs).acoustic_pressure
    iterate = solve_acoustic_pressure_3d(mesh, solver="gmres", **kwargs).acoustic_pressure
    difference = float(np.linalg.norm(iterate - direct)/np.linalg.norm(direct))
    record_property(name, {"difference": difference, **iterative.LAST})
    assert iterative.LAST["residual"] <= 1e-10
    assert difference <= 1e-8, difference


def test_a5_no_shift_needs_twice_the_iterations(monkeypatch, record_property):
    mesh, kwargs = room(1, 3, 16)
    solve_acoustic_pressure_3d(mesh, solver="gmres", **kwargs)
    shifted = iterative.LAST["iterations"]
    monkeypatch.setitem(iterative.INJECT, "shift", 1.0)
    monkeypatch.setattr(iterative, "MAX_ITERATIONS", 2*shifted - 1)   # converging within this cap is under 2 times
    try:
        solve_acoustic_pressure_3d(mesh, solver="gmres", **kwargs)
        unshifted, converged = iterative.LAST["iterations"], True
    except ValueError:
        unshifted, converged = iterative.LAST["iterations"], False
    record_property("a5", {"shifted": shifted, "unshifted": unshifted, "converged": converged})
    assert not converged or unshifted >= 2*shifted, (shifted, unshifted)


def test_a6_driving_at_a_resonance_is_refused(record_property):
    mesh, kwargs = rigid_box(1, 100.0)
    frequency = float(solve_acoustic_modes_3d(mesh, mass_density=RHO, speed_of_sound=C, mode_count=2).frequency[1])
    kwargs["frequency"] = frequency*(1 + 1e-7)
    with pytest.raises(ValueError, match="GMRES stopped after") as refusal:
        solve_acoustic_pressure_3d(mesh, solver="gmres", **kwargs)
    message = str(refusal.value)                               # names what was measured, and no cause it did not find
    assert iterative.LAST["residual"] > 1e-10
    assert f"relative residual of {iterative.LAST['residual']:.3e}" in message
    assert f"{mesh.num_nodes:,} free nodes" in message and "no field is returned" in message
    assert 'solver="direct"' in message and "GiB" in message and "resonance" not in message
    record_property("a6", dict(iterative.LAST))


def test_gmres_refusals(monkeypatch):
    mesh, kwargs = tube(1)
    with pytest.raises(ValueError, match="'direct' or 'gmres'"):
        solve_acoustic_pressure_3d(mesh, solver="minres", **kwargs)
    with pytest.raises(ValueError, match="strictly between 0 and 1"):
        solve_acoustic_pressure_3d(mesh, solver="gmres", relative_tolerance=1.0, **kwargs)

    def missing(option='preconditioner="amg"'):
        raise _amg.AMGUnavailableError(f'{option} needs PyAMG, an optional dependency: pip install "galerkin[amg]"')

    monkeypatch.setattr(_amg, "require", missing)
    with pytest.raises(_amg.AMGUnavailableError, match='solver="gmres"'):
        solve_acoustic_pressure_3d(mesh, solver="gmres", **kwargs)
    solve_acoustic_pressure_3d(mesh, **kwargs)                  # the direct default never needs PyAMG


def test_p2_two_level_cycle_needs_fewer_iterations(monkeypatch, record_property):
    # FA1 in small: the P2 room at 3 wavelengths and 4 elements per wavelength needs fewer iterations with the
    # two-level cycle than with the single V-cycle on the P2 operator (registered: 194 at this level).
    mesh, kwargs = room(2, 3, 4)
    solve_acoustic_pressure_3d(mesh, solver="gmres", **kwargs)
    two_level = iterative.LAST["iterations"]
    monkeypatch.setitem(iterative.INJECT, "two_level", False)
    solve_acoustic_pressure_3d(mesh, solver="gmres", **kwargs)
    single = iterative.LAST["iterations"]
    record_property("fa1_small", {"two_level": two_level, "single": single})
    assert two_level < single, (two_level, single)
