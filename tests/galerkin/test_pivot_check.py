# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._pivot_check: the resonance refusal of the 3D wave solvers and the mechanism refusal of frame3d are those
of the pivots, and a regular system does not copy its factor.

The reference verdict reads every pivot: refused when min |u_kk| <= 1e3 eps max |u_kk|. It is compared on systems
driven at (1 + d) times a discrete eigenfrequency, d from 1e-2 down to 0 (a rigid acoustic box, a closed conducting
cube, and the cube beside an uncoupled regular block, so that the small pivot is not the last one), and, with
frame3d's own threshold 1e-12, on a space frame on the sparse path whose only support is a member of modulus ratio 1
down to 1e-14 (a near-mechanism).
"""
import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as sla

from galerkin import _pivot_check
from galerkin.acoustics3d import solve_acoustic_pressure_3d
from galerkin.assembly3d import assemble_mass_3d, assemble_stiffness_3d
from galerkin.core.spaces import EdgeSpace3D
from galerkin.edge3d import assemble_curlcurl_3d, assemble_edge_mass_3d
from galerkin.mesh3d import box_mesh

DETUNING = [10.0**-e for e in range(2, 16)] + [0.0]


def _acoustic():
    mesh = box_mesh(1.0, 0.8, 0.6, 8, 6, 5)
    return assemble_stiffness_3d(mesh, 1.0).tocsc(), assemble_mass_3d(mesh, 1.0).tocsc(), 10.0


def _cavity():
    space = EdgeSpace3D(box_mesh(1.0, 1.0, 1.0, 4, 4, 4))
    free = np.setdiff1d(np.arange(space.num_edges), space.boundary_edge_ids())
    return (assemble_curlcurl_3d(space)[free][:, free].tocsc(), assemble_edge_mass_3d(space)[free][:, free].tocsc(),
            20.0)


def _systems(name):
    stiffness, mass, near = _acoustic() if name == "acoustic box" else _cavity()
    value = float(sla.eigsh(stiffness, k=1, M=mass, sigma=near, which="LM", v0=np.ones(mass.shape[0]))[0][0])
    for d in DETUNING:
        matrix = (stiffness - value*(1.0 + d)**2*mass).astype(complex).tocsc()
        if name == "cavity beside a regular block":
            block = sp.diags([1.0, 4.0, 1.0], [-1, 0, 1], shape=(300, 300))
            matrix = sp.block_diag([matrix, block], format="csc").astype(complex)
        yield d, matrix


def _reference(lu, tolerance=1e3*np.finfo(float).eps):
    pivots = np.abs(lu.U.diagonal())
    return float(pivots.min()/pivots.max()), bool(pivots.min() > tolerance*pivots.max())


@pytest.mark.parametrize("name", ["acoustic box", "closed cavity", "cavity beside a regular block"])
def test_the_verdict_is_that_of_the_pivots(name):
    verdicts = []
    for d, matrix in _systems(name):
        lu = sla.splu(matrix, permc_spec="MMD_AT_PLUS_A")
        ratio, accepted = _reference(lu)
        estimate = _pivot_check.reciprocal_condition(matrix, lu)
        print(f"{name}, d = {d:.0e}: pivot ratio {ratio:.1e}, estimate {estimate:.1e}, accepted {accepted}")
        assert _pivot_check.pivots_accepted(matrix, lu) == accepted
        if not accepted:                       # the screen sends it to the pivots with a decade to spare
            assert estimate <= 0.1*_pivot_check.SCREEN
        verdicts.append(accepted)
    assert verdicts[0] and not verdicts[-1]    # the ladder crosses the threshold


class _NoCopy:
    """A factor whose U may not be read."""

    def __init__(self, lu):
        self.lu = lu

    @property
    def U(self):
        raise AssertionError("the factor was copied")

    def solve(self, b, trans="N"):
        return self.lu.solve(b, trans=trans)


def test_a_regular_system_does_not_copy_its_factor(monkeypatch):
    from galerkin import acoustics3d
    real = acoustics3d.splu
    monkeypatch.setattr(acoustics3d, "splu", lambda *a, **k: _NoCopy(real(*a, **k)))
    mesh = box_mesh(1.0, 0.8, 0.6, 6, 5, 4)
    drive = dict(mass_density=1.2, speed_of_sound=343.0, outward_normal_velocity={"x0": 1.0},
                 specific_acoustic_impedance={"x1": 400.0})
    assert np.all(np.isfinite(solve_acoustic_pressure_3d(mesh, frequency=200.0, **drive).acoustic_pressure))
    # with the screen above every estimate the same solve does read the pivots
    monkeypatch.setattr(_pivot_check, "SCREEN", np.inf)
    with pytest.raises(AssertionError, match="copied"):
        solve_acoustic_pressure_3d(mesh, frequency=200.0, **drive)


def test_a_non_finite_solve_goes_to_the_pivots():
    class Broken:
        U = sp.diags([1.0, 1e-20])

        def solve(self, b, trans="N"):
            return np.full_like(b, np.nan)

    assert _pivot_check.reciprocal_condition(sp.eye(2, format="csc"), Broken()) == 0.0
    assert not _pivot_check.pivots_accepted(sp.eye(2, format="csc"), Broken())


class _Checked(Exception):
    """Ends a solve once its pivot check has been compared."""


def test_the_frame_verdict_is_that_of_the_pivots(monkeypatch):
    from galerkin import frame3d
    verdicts, shape = [], (3, 3, 57)
    index = {p: a for a, p in enumerate(np.ndindex(shape))}
    last = len(index)
    nodes = np.array(list(index) + [(-1, 0, 0)], dtype=float)
    section = frame3d.circle_section(radius=0.05, poisson_ratio=0.3)

    def member(a, b, axis, ratio=1.0):
        return frame3d.Member(a, b, section=section, youngs_modulus=2e11*ratio, shear_modulus=8e10*ratio,
                              orientation=(0, 0, 1) if axis < 2 else (1, 0, 0))

    def check(matrix, lu, tolerance):
        ratio, accepted = _reference(lu, tolerance)
        estimate = _pivot_check.reciprocal_condition(matrix, lu)
        print(f"{matrix.shape[0]} unknowns: pivot ratio {ratio:.1e}, estimate {estimate:.1e}, accepted {accepted}")
        assert tolerance == 1e-12
        assert _pivot_check.pivots_accepted(matrix, lu, tolerance) == accepted
        assert accepted or estimate <= 0.1*_pivot_check.SCREEN
        verdicts.append(accepted)
        raise _Checked

    lattice = [member(a, index[q], axis) for p, a in index.items() for axis in range(3)
               if (q := tuple(p[i] + (i == axis) for i in range(3))) in index]
    monkeypatch.setattr(frame3d, "_pivots_accepted", check)
    for exponent in (0, 4, 6, 8, 14):
        with pytest.raises(_Checked):
            frame3d.solve_frame_3d(nodes, lattice + [member(last, 0, 0, 10.0**-exponent)], held={last: "clamped"},
                                   force={last - 1: (1.0, 0.0, 0.0)})
    assert verdicts[0] and not verdicts[-1]    # the ladder crosses the threshold


@pytest.mark.parametrize("shape", [(1.0, 0.8, 0.6), (1.0, 0.8, 0.006)])
def test_a_resonance_is_refused_whatever_the_elimination_order(shape, monkeypatch):
    """The dissected factor used to pass its pivot test up to 1e-11 beside a resonance that partial pivoting refuses,
    and returned pressures of 1e13 Pa and more. Near a singular system partial pivoting now decides, to the bit."""
    from galerkin import acoustics3d
    from galerkin.acoustics3d import solve_acoustic_modes_3d
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    mesh = QuadraticMesh3D.from_mesh(box_mesh(*shape, 4, 4, 3))
    fluid = dict(mass_density=1.2, speed_of_sound=343.0)
    resonance = float(solve_acoustic_modes_3d(mesh, mode_count=2, **fluid).frequency[1])

    def solve(couplings, offset):
        monkeypatch.setattr(acoustics3d, "DISSECTION_COUPLINGS", couplings)
        try:
            return solve_acoustic_pressure_3d(mesh, frequency=resonance*(1 + offset),
                                              outward_normal_velocity={"x0": 1.0}, **fluid).acoustic_pressure
        except ValueError as error:
            assert "resonance" in str(error)
            return None

    refused = 0
    for offset in (0.0, 1e-15, -1e-15, 1e-14, 1e-13, -1e-13, 1e-12, 1e-11):
        pivoted, dissected = solve(np.inf, offset), solve(0, offset)
        refused += pivoted is None
        assert (pivoted is None) == (dissected is None), offset
        if pivoted is not None and abs(offset) <= 1e-13:
            assert np.array_equal(pivoted, dissected), offset
    assert refused
    far = solve(np.inf, 0.1), solve(0, 0.1)                             # away from it the dissected factor is used
    assert not np.array_equal(*far) and np.max(np.abs(far[0] - far[1])) <= 1e-10*np.max(np.abs(far[0]))
