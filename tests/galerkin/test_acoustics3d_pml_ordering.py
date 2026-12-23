"""The nested-dissection factor of acoustic solves (always with a perfectly matched layer, without one
unless the mesh is small or slender), and its way back to SciPy's
default ordering and partial pivoting (galerkin.acoustics3d._direct_factor)."""

import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import acoustics3d as ac
from galerkin.mesh3d import Mesh3D, box_mesh
from test_acoustics3d import C, K_TUBE, RHO, RHO_C, V0, space, tube_solve
from test_acoustics3d_pml import FREQUENCY_C, pml_solve

CASES = [("a", 2, 1), ("c", 1, 1), ("c", 1, 2)]                          # (case, m, order)


def _options(monkeypatch, fail=None):
    """Record the ordering of every factor; ``fail`` spoils the dissected one."""
    seen = []

    class Wrong:
        def __init__(self, lu):
            self.lu, self.U = lu, lu.U

        def solve(self, b, trans="N"):
            return self.lu.solve(b, trans=trans)*(1 + 1e-6)

    def spy(matrix, **options):
        seen.append(options.get("permc_spec", "default"))
        if options and fail == "zero pivot":
            raise RuntimeError("Factor is exactly singular")
        lu = splu(matrix, **options)
        return Wrong(lu) if options and fail == "residual" else lu
    monkeypatch.setattr(ac, "splu", spy)
    return seen


def _default(monkeypatch, *case):
    with monkeypatch.context() as patch:
        patch.setattr(ac, "dissected_factor", lambda *args, **options: None)
        return pml_solve(*case, FREQUENCY_C)[1]


@pytest.mark.parametrize("case", CASES)
def test_the_pressure_is_that_of_the_default_ordering(case, monkeypatch):
    before = _default(monkeypatch, *case)
    seen = _options(monkeypatch)
    pressure = pml_solve(*case, FREQUENCY_C)[1]
    assert seen == ["NATURAL"]
    difference = np.max(np.abs(pressure - before))/np.max(np.abs(before))
    print(f"{case}: largest difference {difference:.1e} of the largest pressure")
    assert difference <= 1e-10


@pytest.mark.parametrize("fail", ["zero pivot", "residual"])
def test_a_failed_factor_goes_back_to_the_default_ordering(fail, monkeypatch):
    before = _default(monkeypatch, *CASES[1])
    seen = _options(monkeypatch, fail)
    assert np.array_equal(pml_solve(*CASES[1], FREQUENCY_C)[1], before)
    assert seen == ["NATURAL", "default"]


def _box(n, order):
    """A 1 x 0.8 x 0.7 m box driven at x0, absorbing at x1, with a pressure prescribed at z1: no layer."""
    mesh = space(box_mesh(1.0, 0.8, 0.7, n, n, n), order)
    return ac.solve_acoustic_pressure_3d(mesh, frequency=300.0, mass_density=RHO, speed_of_sound=C,
                                         outward_normal_velocity={"x0": -V0},
                                         specific_acoustic_impedance={"x1": 2*RHO_C},
                                         prescribed_acoustic_pressure={"z1": 1.0 + 0.5j}).acoustic_pressure


@pytest.mark.parametrize("n,order", [(17, 1), (9, 2)])
def test_without_a_layer_a_large_solve_agrees_with_the_default_ordering(n, order, monkeypatch):
    with monkeypatch.context() as patch:
        patch.setattr(ac, "dissected_factor", lambda *args, **options: None)
        before = _box(n, order)
    seen = _options(monkeypatch)
    pressure = _box(n, order)
    assert seen == ["NATURAL"]
    difference = np.max(np.abs(pressure - before))/np.max(np.abs(before))
    print(f"P{order}, n = {n}: largest difference {difference:.1e} of the largest pressure")
    assert difference <= 1e-10


@pytest.mark.parametrize("fail", ["zero pivot", "residual"])
def test_without_a_layer_a_failed_factor_goes_back_to_the_default_ordering(fail, monkeypatch):
    with monkeypatch.context() as patch:
        patch.setattr(ac, "dissected_factor", lambda *args, **options: None)
        before = _box(17, 1)
    seen = _options(monkeypatch, fail)
    assert np.array_equal(_box(17, 1), before)
    assert seen == ["NATURAL", "default"]


def test_a_dissected_solve_is_refined_once():
    """Half air, half water, 1,864 Hz: without the step this mesh lost two digits (1.7e-10, no resonance near)."""
    box = box_mesh(1.0, 1.0, 1.0, 9, 9, 9)
    half = (box.nodes[box.tets].mean(axis=1)[:, 0] > 0.5).astype(int)
    mesh = space(Mesh3D(box.nodes, box.tets, regions=half, region_names=["air", "water"],
                        tagged_faces=box.tagged_faces), 2)
    systems, direct = [], ac._direct_factor

    def keep(matrix, points, layered):
        systems.append((matrix, direct(matrix, points, layered)))
        return systems[-1][1]
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(ac, "_direct_factor", keep)
        ac.solve_acoustic_pressure_3d(mesh, frequency=1864.0, mass_density={"air": 1.2, "water": 1000.0},
                                      speed_of_sound={"air": 343.0, "water": 1480.0},
                                      outward_normal_velocity={"x0": -V0}, specific_acoustic_impedance={"x1": 1.48e6})
    (matrix, factor), = systems
    assert factor.refined is matrix
    load, former = matrix @ np.exp(1j*np.arange(matrix.shape[0])), splu(matrix)
    reference = former.solve(load)
    reference = reference + former.solve(load - matrix @ reference)
    assert np.max(np.abs(factor.solve(load) - reference)) <= 1e-10*np.max(np.abs(reference))


def test_a_small_or_slender_mesh_without_a_layer_keeps_the_default_ordering(monkeypatch):
    seen = _options(monkeypatch)
    tube_solve(20, 1, K_TUBE, RHO_C)
    _box(12, 1)
    duct = box_mesh(20.0, 0.1, 0.1, 1000, 2, 2)                               # 9,009 nodes
    ac.solve_acoustic_pressure_3d(duct, frequency=300.0, mass_density=RHO,
                                  speed_of_sound=C, outward_normal_velocity={"x0": -V0},
                                  specific_acoustic_impedance={"x1": RHO_C})
    assert seen == ["default"]*3


@pytest.mark.parametrize("scale", [1e-6, 1.0, 1e3])
def test_the_section_count_of_a_box(scale):
    points = box_mesh(4.0, 1.0, 0.5, 40, 10, 5).nodes*scale
    assert ac._section_nodes(points) == pytest.approx((41*11*6/2.0)**(2/3)*0.5, rel=1e-12)
    assert ac._section_nodes(points[:0]) == ac._section_nodes(0*points) == 0
