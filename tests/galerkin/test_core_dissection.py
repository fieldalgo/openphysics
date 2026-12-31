"""galerkin.core.dissection: the nested-dissection order and the factor that solves in the original order."""

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from galerkin.core.dissection import OrderedFactor, along_the_body, cross_section, elimination_work, nested_dissection


def _grid(n, seed=0):
    """A complex-symmetric 27-point matrix on an n^3 grid in random numbering, and the positions."""
    line = sp.diags([np.ones(n - 1), np.ones(n), np.ones(n - 1)], [-1, 0, 1])
    pattern = sp.kron(sp.kron(line, line), line).tocoo()
    rng = np.random.default_rng(seed)
    upper = sp.triu(sp.coo_array((rng.normal(size=pattern.nnz) + 1j*rng.normal(size=pattern.nnz),
                                  (pattern.row, pattern.col)), shape=pattern.shape), 1)
    matrix = (upper + upper.T + sp.eye_array(n**3)*(40 + 3j)).tocsc()
    points = np.stack(np.meshgrid(*[np.arange(n)*1.0]*3, indexing="ij"), axis=-1).reshape(-1, 3)
    shuffle = rng.permutation(n**3)
    return matrix[shuffle][:, shuffle].tocsc(), points[shuffle]


def _factor(matrix, order):
    return OrderedFactor(splu(matrix[order][:, order].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.01,
                              options={"SymmetricMode": True}), order)


def test_the_order_is_a_permutation_with_less_fill_than_minimum_degree():
    matrix, points = _grid(16)
    order = nested_dissection(matrix, points)
    assert np.array_equal(np.sort(order), np.arange(len(points)))
    degree = splu(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01, options={"SymmetricMode": True})
    factor = _factor(matrix, order)
    print(f"entries: dissection {factor.nnz}, minimum degree {degree.nnz}")
    assert factor.nnz < degree.nnz


@pytest.mark.parametrize("columns", [None, 3])
@pytest.mark.parametrize("trans", ["N", "T", "H"])
def test_the_factor_solves_in_the_original_order(trans, columns):
    matrix, points = _grid(7)
    factor = _factor(matrix, nested_dissection(matrix, points))
    rng = np.random.default_rng(1)
    b = rng.normal(size=len(points) if columns is None else (len(points), columns)) + 0j
    operator = {"N": matrix, "T": matrix.T, "H": matrix.conj().T}[trans]
    assert np.max(np.abs(operator @ factor.solve(b, trans) - b)) <= 1e-13*np.max(np.abs(b))
    assert factor.shape == matrix.shape
    assert np.allclose(np.sort(np.abs(factor.U.diagonal())), np.sort(np.abs(factor.lu.U.diagonal())), rtol=0, atol=0)


@pytest.mark.parametrize("scale", [1e-9, 0.1, 3.0, 1e6])
def test_the_order_does_not_depend_on_the_length_unit_or_on_rounding(scale):
    matrix, points = _grid(9)
    order = nested_dissection(matrix, points)
    noise = np.random.default_rng(2).uniform(-1, 1, points.shape)*1e-15*9
    assert np.array_equal(nested_dissection(matrix, (points + noise)*scale + 5*scale), order)


def test_groups_stay_together():
    matrix, points = _grid(6)
    pairs = sp.kron(matrix, np.ones((2, 2))).tocsc()
    order = nested_dissection(pairs, np.repeat(points, 2, axis=0), np.arange(2*len(points))//2)
    assert np.array_equal(order[::2]//2, order[1::2]//2)
    assert np.array_equal(order[::2]//2, nested_dissection(matrix, points))


def test_no_split_is_possible_when_every_point_is_the_same_or_there_is_none():
    matrix, points = _grid(4)
    assert np.array_equal(nested_dissection(matrix, 0*points), np.arange(64))
    assert nested_dissection(sp.csc_array((0, 0)), np.zeros((0, 3))).shape == (0,)
    with pytest.raises(ValueError, match="points"):
        nested_dissection(matrix, points[:, :2])


def test_the_second_order_matrices_from_one_table_are_the_separate_ones():
    # galerkin._nedelec2_3d: symmetric to rounding, and equal to the four-factor sum they replace
    from galerkin import _nedelec2_3d as nedelec
    from galerkin.mesh3d import box_mesh
    space = nedelec.Nedelec2Space3D(box_mesh(1.0, 0.7, 1.3, 2, 2, 3))
    vals, curls, volume = space._tet_tables()
    coefficient = np.random.default_rng(3).uniform(0.5, 2.0, len(volume))
    curlcurl, mass = space.curlcurl_and_masses(coefficient)
    for matrix, alone, functions, scale in ((curlcurl, space.curlcurl(), curls, volume),
                                            (mass, space.mass(coefficient), vals, volume*coefficient)):
        assert abs(matrix - alone).max() == 0
        assert abs(matrix - matrix.T).max() <= 1e-14*abs(matrix).max()
        local = np.einsum("q,t,tqad,tqbd->tab", nedelec.VOLUME_WEIGHTS, scale, functions, functions)
        assert abs(matrix - space._assemble(local)).max() <= 1e-14*abs(matrix).max()


def test_a_complex_factor_solves_a_real_right_hand_side():
    """As SuperLU's own factor does; the imaginary part of the solution was dropped with a warning."""
    matrix = sp.csc_matrix(np.array([[2.0 + 1.0j, 0.5, 0.0], [0.5, 3.0, 1.0j], [0.0, 1.0j, 1.0 - 2.0j]]))
    order, b = np.array([2, 0, 1]), np.array([1.0, -2.0, 0.5])
    for refined in (None, matrix):
        factor = OrderedFactor(splu(matrix[order][:, order].tocsc()), order, refined)
        assert np.abs(factor.solve(b) - np.linalg.solve(matrix.toarray(), b)).max() < 1e-15


def test_a_refined_factor_corrects_its_solves_once():
    """One step squares the relative error 1e-6 of a wrong factor; second-order Maxwell factors take it."""
    from galerkin._maxwell3d_pml import symmetric_factor
    n = 60
    a = sp.random(n, n, density=0.1, random_state=1) + sp.random(n, n, density=0.1, random_state=2) * 1j
    a = (a + a.T + 10 * sp.eye(n)).tocsc()
    points = np.random.default_rng(3).random((n, 3))
    assert symmetric_factor(a, points).refined is None                                  # first order: as it was
    assert symmetric_factor(a, points, np.arange(n) // 2).refined is a
    order, x = np.arange(n)[::-1], np.exp(1j * np.arange(n))
    lu = splu(a[order][:, order].tocsc())

    class Wrong:
        def solve(self, b, trans="N"):
            return lu.solve(b, trans=trans) * (1.0 + 1e-6)
    plain, refined = (OrderedFactor(Wrong(), order, m).solve(a @ x) for m in (None, a))
    assert 0.9e-6 < np.abs(plain - x).max() < 1.1e-6
    assert np.abs(refined - x).max() < 1e-11
    assert 0.9e-6 < np.abs(OrderedFactor(Wrong(), order, a).solve(a.T @ x, "T") - x).max() < 1.1e-6
    both = OrderedFactor(Wrong(), order, a).solve(a @ np.stack([x, 2 * x], axis=1))
    assert np.abs(both - np.stack([x, 2 * x], axis=1)).max() < 1e-11


@pytest.mark.parametrize("phase", [1.0, np.exp(0.3j)])
def test_the_checked_factor_of_a_real_and_of_a_complex_matrix(phase):
    """The check solve of a real matrix is real: SuperLU's real factor refuses a complex right-hand side."""
    from galerkin.core.dissection import backward_error, dissected_factor
    line = sp.diags([-np.ones(5), 2.5 * np.ones(6), -np.ones(5)], [-1, 0, 1])
    eye = sp.eye(6)
    matrix = sp.csc_matrix(phase * (sp.kron(sp.kron(line, eye), eye) + sp.kron(sp.kron(eye, line), eye)
                                    + sp.kron(sp.kron(eye, eye), line)))
    points = np.stack(np.meshgrid(*3 * [np.arange(6.0)], indexing="ij"), axis=-1).reshape(-1, 3)
    factor = dissected_factor(splu, matrix, points)
    assert factor is not None and backward_error(matrix, factor) < 1e-14
    x = np.linspace(1.0, 2.0, len(points)) * phase
    solution = factor.solve(matrix @ x)
    assert solution.dtype == matrix.dtype and np.abs(solution - x).max() < 1e-13

    class Wrong:
        def solve(self, b, trans="N"):
            return factor.solve(b, trans) * (1.0 + 1e-6)
    assert 1e-8 < backward_error(matrix, Wrong()) < 1e-5


@pytest.mark.parametrize("sides", [(1.0, 1.0, 1.0), (1e-6, 1e-6, 1e-6), (1.0, 100.0, 0.01), (1e3, 1.0, 1.0)])
def test_the_layers_of_a_grid_do_not_depend_on_the_shape_of_its_cells(sides):
    """A 9 x 7 x 5 grid coupled along its axes: 280, 270 and 252 couplings along x, y and z."""
    from galerkin.core.dissection import cross_section
    counts = (9, 7, 5)
    line = [sp.diags([np.ones(n - 1), np.ones(n), np.ones(n - 1)], [-1, 0, 1]) for n in counts]
    eye = [sp.eye(n) for n in counts]
    matrix = sp.csc_matrix(sp.kron(sp.kron(line[0], eye[1]), eye[2]) + sp.kron(sp.kron(eye[0], line[1]), eye[2])
                           + sp.kron(sp.kron(eye[0], eye[1]), line[2]))
    axes = [np.linspace(0.0, side, n) for side, n in zip(sides, counts)]
    points = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    layers, couplings = cross_section(matrix, points)
    x, y, z = 8*802/280, 6*802/270, 4*802/252                                  # cells over the share of the couplings
    assert layers == pytest.approx(z, rel=1e-12)
    assert couplings == pytest.approx(z*y*(315 + 2*802)/315, rel=1e-12) and y < x
    assert cross_section(matrix, points*[1, 1, 0]) == (0.0, 0.0)
    assert cross_section(matrix[:0, :0], points[:0]) == cross_section(sp.eye(4, format="csc"), points[:4]) == (0.0, 0.0)


def _turned(points, degrees=40.0, axis=(1.0, 1.0, 1.0)):
    angle, unit = np.radians(degrees), np.asarray(axis) / np.linalg.norm(axis)
    cross = np.cross(np.eye(3), unit)
    return points @ (np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * cross @ cross)


@pytest.mark.parametrize("sides", [(30, 5, 5), (16, 16, 3), (12, 9, 7)])
def test_a_turned_body_is_cut_like_one_along_the_axes(sides):
    """Bars and plates that lie aslant were measured as thick and cut slantwise."""
    lines = [sp.diags([np.ones(n - 1), np.ones(n), np.ones(n - 1)], [-1, 0, 1]) for n in sides]
    matrix = (sp.kron(sp.kron(lines[0], lines[1]), lines[2]) + 40 * sp.eye_array(int(np.prod(sides)))).tocsc()
    points = np.stack(np.meshgrid(*[np.arange(n) * 1.0 for n in sides], indexing="ij"), axis=-1).reshape(-1, 3)
    assert along_the_body(points) is points                            # along the axes: kept to the bit
    measured, fill = cross_section(matrix, points), _factor(matrix, nested_dissection(matrix, points)).nnz
    for degrees, axis in ((40.0, (1, 1, 1)), (25.0, (0, 0, 1)), (70.0, (1, -2, 0.5))):
        slanted = _turned(points, degrees, axis) + 100.0
        assert np.allclose(cross_section(matrix, slanted), measured, rtol=1e-6)
        assert _factor(matrix, nested_dissection(matrix, slanted)).nnz <= 1.1 * fill


def test_bodies_without_a_volume_keep_or_find_their_axes():
    line = np.arange(10.0)[:, None]
    for points in (np.zeros((1, 3)), np.zeros((5, 3)), line * [1.0, 0.0, 0.0]):
        assert np.array_equal(along_the_body(points), points)
    along = along_the_body(line * [1.0, 1.0, 1.0])
    assert np.allclose(np.sort(np.ptp(along, axis=0)), [0.0, 0.0, 9 * np.sqrt(3)], atol=1e-12)


def test_last_unknowns_follow_the_others_of_their_part():
    """The marked unknowns follow at least half of those they are coupled to; the order of the rest stays."""
    matrix, points = _grid(6)
    order = nested_dissection(matrix, points)
    last = np.arange(len(points)) % 3 == 0
    moved = nested_dissection(matrix, points, last=last)
    assert np.array_equal(np.sort(moved), np.arange(len(points)))
    assert np.array_equal(nested_dissection(matrix, points, last=np.zeros(len(points), bool)), order)
    assert not np.array_equal(moved, order)
    assert np.array_equal(moved[~last[moved]], order[~last[order]])
    place = np.argsort(moved)
    for unknown in np.flatnonzero(last):
        coupled = np.setdiff1d(matrix[:, [unknown]].nonzero()[0], np.flatnonzero(last))
        assert 2 * np.sum(place[coupled] < place[unknown]) >= len(coupled)


def test_a_last_unknown_cut_off_from_its_neighbours_waits_for_them():
    """One unknown coupled only to those of the separator is eliminated after them, not first in its own part."""
    n = 60
    line = np.arange(n - 1)
    rows, cols = np.concatenate([line, line + 1, [n, n // 2]]), np.concatenate([line + 1, line, [n // 2, n]])
    matrix = sp.csc_array((np.ones(2 * n), (rows, cols)), shape=(n + 1, n + 1)) + 4.0 * sp.eye_array(n + 1, format="csc")
    points = np.zeros((n + 1, 3))
    points[:n, 0] = np.arange(n)
    for x in (10.0, 50.0):                                             # on either side of the separator
        points[n, 0] = x
        place = np.argsort(nested_dissection(matrix.tocsc(), points, last=np.arange(n + 1) == n))
        assert place[n] > place[n // 2]


def test_the_work_is_counted_on_the_graph_alone():
    """A chain of 640: single nodes cut it, the first touching none of the others and each next one or two."""
    chain = sp.diags_array([1.0, 1.0, 1.0], offsets=[-1, 0, 1], shape=(640, 640)).tocsc()
    work, depth = elimination_work(chain)
    assert depth == 640 and 1 + 4*2 < work <= 9*127
    assert work >= depth and elimination_work(chain, 1)[0] >= depth          # narrow, and still not stopped too early
    matrix, points = _grid(12)
    work, depth = elimination_work(matrix)
    assert elimination_work(matrix*7.0) == (work, depth) and depth >= 12
    for enough in (1, work//depth, work//depth + 1, 100*work):               # the early stop says the same
        early, levels = elimination_work(matrix, enough)
        assert (early >= enough*levels) == (work >= enough*depth)
    two = sp.block_diag([matrix, matrix], format="csc")                     # two bodies that do not touch: twice the work of one
    assert elimination_work(two)[1] == depth and work <= elimination_work(two)[0] <= 2*work
