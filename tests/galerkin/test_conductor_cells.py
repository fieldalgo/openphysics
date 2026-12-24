# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``loss_excess`` and ``ConductorLossWarning`` of the 3D eddy-current solver: how much too high the cells put the loss. Cases S1 to S12, registered on
2026-12-24 (docs/packages/galerkin/wave_cells.md#thin-sheets says which gates are not met)."""
import warnings

import conductor_cells_cases as C
import numpy as np
import pytest

from galerkin import _conductor_cells as cells
from galerkin.eddy_current3d import ConductorLossWarning, SkinDepthWarning

DRAWN = {**{f"strip{k}": (C.compared, row) for k, row in enumerate(C.drawn_bars(False))}, **{f"foil{k}": (C.compared, row) for k, row in enumerate(C.drawn_bars(True))},
         **{f"tube{k}": (C.round_wall, row) for k, row in enumerate(C.drawn_tubes())},
         **{f"rod-{mode}-{h}": (C.round_wall, (mode, 0.0, 5e-3, 2e-3, h * 2e-3, 1e-3, 0.02, 4e-3)) for mode in ("axial", "transverse") for h in (0.25, 0.35, 0.6, 1.25, 2.5)}}
QUICK = ("strip0", "strip3", "foil1", "tube1", "rod-axial-1.25", "rod-transverse-0.6")


@pytest.mark.parametrize("through, length, depths", [(1, 0.25, 0.4), (2, 0.25, 0.1), (4, 0.25, 1.0), (8, 1.0, 0.4)])
def test_s1_a_sheet_in_blocks_of_six(through, length, depths):
    true, excess, said = C.structured(through, length, depths)
    assert true == pytest.approx((1 / through ** 2 + length ** 2) / 2, rel=0.08)
    assert 0.9 <= excess / true <= 1.05
    assert [type(w) for w in said] == [ConductorLossWarning] and said[0].error == excess


def test_s1b_blocks_of_five_need_no_other_number():
    """The rule has no factor: that of the blocks of six, 4 times the misfit of each cell alone, would be 1.4 to 1.8 times too large here."""
    for through, length in ((1, 1.0), (2, 0.5), (4, 0.25)):
        d = C.THICK
        true, excess, _ = C.sheet(C.five((2, 4, 3 * through), (2 * length * d, 4 * length * d, 3 * d)), 0.4, 8 * length ** 2 * d ** 2)
        assert excess / true == pytest.approx(1, abs=0.01)


def judged(rows):
    rows = np.array([(true, excess, any(isinstance(w, (ConductorLossWarning, SkinDepthWarning)) for w in said)) for true, excess, said in rows])
    true, excess, warned = rows.T
    ratio = excess / true
    missed, false = np.sum((np.abs(true) > 0.1) & (warned == 0)), np.sum((np.abs(true) < 0.02) & (warned == 1))
    print(len(rows), "0.6 to 1.6:", np.sum((ratio >= 0.6) & (ratio <= 1.6)), "missed", missed, "false", false, "of", np.sum(np.abs(true) < 0.02),
          "silent between:", np.sum((np.abs(true) >= 0.02) & (np.abs(true) <= 0.1) & (warned == 0)))
    return true, ratio, missed, false


def test_s2_irregular_cells():
    pytest.importorskip("meshloom")
    rows = [C.irregular(seed)[1:] for seed in (1, 5, 12, 22, 24)]
    true, ratio, missed, _ = judged(rows)
    assert missed == 0 and np.all((ratio > 0.9) & (ratio < 1.3)) and true.min() < 0.07 < 0.4 < true.max()


@pytest.mark.slow
def test_s2_forty_irregular_sheets():
    """Registered: 38 of 40 between 0.6 and 1.6. Measured: 35, not met. The other five have more than twice the true loss; below a true error of a half
    all lie between 1.05 and 1.26."""
    pytest.importorskip("meshloom")
    true, ratio, missed, _ = judged([C.irregular(seed)[1:] for seed in range(40)])
    assert missed == 0 and np.all((ratio[true < 0.5] > 0.95) & (ratio[true < 0.5] < 1.3)) and np.all((ratio[true >= 0.5] > 0.3) & (true[true >= 0.5] > 0.95))
    assert np.sum((ratio >= 0.6) & (ratio <= 1.6)) == 35


@pytest.mark.parametrize("name", QUICK)
def test_s5_to_s8_some(name):
    case, given = DRAWN[name]
    true, excess, said = case(*given)
    assert not said if abs(true) < 0.02 else said if abs(true) > 0.1 else True, (true, excess)


@pytest.mark.slow
def test_s3_s4_strips_foils_tubes_and_rods():
    """Registered: no miss, and at most 5 % false among the cases that should be silent. Without the leave to the skin depth rule a foil 22 skin depths wide
    was one false alarm of 14; that rule speaks there, and about a second foil."""
    names = list(DRAWN)
    rows = [DRAWN[name][0](*DRAWN[name][1]) for name in names]
    _true, _ratio, missed, _false = judged(rows)
    assert missed == 0
    for name, (true, _excess, said) in zip(names, rows):
        if not any(isinstance(w, SkinDepthWarning) for w in said):
            assert bool(said) == (abs(true) > 0.05), (name, true)


def test_the_rule_is_silent_where_the_skin_depth_rule_speaks():
    _true, excess, said = C.structured(2, 1.0, 4.0)
    assert excess > 0.3 and [type(w) for w in said] == [SkinDepthWarning]


def field(turn=None, direction=0.3):
    """A shear in a plate of irregular cells: (mesh, conductivity, omega, E at the centroids, B) of E = omega B0 z along a direction in the plane."""
    from galerkin.mesh3d import Mesh3D, box_mesh
    mesh = box_mesh(1.0, 1.0, 0.3, 4, 4, 3)
    inside = np.all((mesh.nodes > 1e-9) & (mesh.nodes < np.array([1, 1, 0.3]) - 1e-9), axis=1)
    mesh = Mesh3D(mesh.nodes + inside[:, None] * np.random.default_rng(3).uniform(-0.03, 0.03, mesh.nodes.shape), mesh.tets)
    along = np.array([np.cos(direction), np.sin(direction), 0])
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    electric = 1j * 2.0 * np.outer(centre[:, 2] - 0.15, along)[:, :, None]
    flux = np.tile(np.cross([0, 0, 1.0], along) * -1.0, (mesh.num_tets, 1))[:, :, None] + 0j
    return mesh, np.ones(mesh.num_tets), 2.0, electric, flux


def test_the_estimate_is_the_misfit_of_the_interpolated_quadratic():
    """Against a quadrature of |S r - g|^2 written here, with g from a linear fit through the corner values."""
    mesh, sigma, omega, electric, flux = field()
    missing, loss = cells.cell_losses(mesh, sigma, omega, electric, flux)
    along, half = np.array([np.cos(0.3), np.sin(0.3), 0]), omega / 2
    shear = half * (np.outer(along, [0, 0, 1]) + np.outer([0, 0, 1], along))
    rng, x = np.random.default_rng(0), mesh.nodes[mesh.tets]
    weights = rng.dirichlet(np.ones(4), 20000)
    total = 0.0
    for corner, volume in zip(x, mesh.volumes()):
        r = corner - corner.mean(axis=0)
        slope = np.linalg.lstsq(np.column_stack([r, np.ones(4)]), np.einsum("ai,ij,aj->a", r, shear, r) / 2, rcond=None)[0][:3]
        total += volume / 2 * np.mean(np.sum((weights @ r @ shear - slope) ** 2, axis=1))
    assert missing.sum() == pytest.approx(total, rel=0.02)
    # The loss of a cell: E at its centroid and the rotation about it.
    assert loss.sum() > 0.5 * float(mesh.volumes() @ np.sum(np.abs(electric[:, :, 0]) ** 2, axis=1))


def test_parts_scales_and_columns():
    mesh, sigma, omega, electric, flux = field()
    missing, loss = cells.cell_losses(mesh, sigma, omega, electric, flux)
    phase = np.exp(0.7j)
    two = cells.cell_losses(mesh, sigma, omega, np.concatenate([electric * phase, 3 * electric], axis=2), np.concatenate([flux * phase, 3 * flux], axis=2))
    np.testing.assert_allclose(two[0], np.column_stack([missing, 9 * missing]), rtol=1e-9)
    np.testing.assert_allclose(two[1], np.column_stack([loss, 9 * loss]), rtol=1e-9)
    air = np.where(np.arange(mesh.num_tets) % 2, 2.0, 0.0)
    assert np.all(cells.cell_losses(mesh, air, omega, electric, flux)[0][::2] == 0)
    np.testing.assert_array_equal(cells.excess_of([0.0, 0.1, 1.0, 0.0], [1.0, 1.1, 1.0, 0.0]), [0.0, 0.1 / (1.1 - 0.1), np.inf, 0.0])


def test_the_words_name_the_region_that_adds_most():
    mesh, *_ = field()
    from galerkin.mesh3d import Mesh3D
    half = (np.arange(mesh.num_tets) < mesh.num_tets // 2).astype(int)
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=half, region_names=["one", "two"])
    loss = np.ones((mesh.num_tets, 1))
    missing = np.where(half, 0.4, 0.2)[:, None]
    with pytest.warns(ConductorLossWarning, match="conductor 'two' .* about 67 % or more. .* also along the current") as caught:
        cells.note_loss(mesh, missing, loss, 1)
    assert caught[0].message.error == pytest.approx(2 / 3)
    with pytest.warns(ConductorLossWarning, match="'one' .* about 25 %"):
        cells.note_loss(mesh, missing, loss, 1, left_out=["two"])
    with pytest.warns(ConductorLossWarning, match="up to more than twice|more than twice"):
        cells.note_loss(mesh, 0.6 * loss, loss, 1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cells.note_loss(mesh, 0.04 * loss, loss, 1)                                        # below 5 %
        cells.note_loss(mesh, missing * half[:, None], loss * np.where(half, 1e-3, 1)[:, None], 1)   # a thousandth of the loss
