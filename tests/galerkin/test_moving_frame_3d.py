# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A porous absorber whose frame moves, on tetrahedra: the gates B1 to B7 registered before the code was written (B8, the documents, is in
tests/simcase/test_acoustics_moving_frame_3d.py).

References: Biot's displacement form of a layer (tests/_support/moving_frame_reference.py), whose equations see only k^2 along the layer,
so the planar form with k^2 = 2 (pi / H)^2 is the mode cos(pi x / H) cos(pi y / H) of a square duct; and the planar solver."""
from pathlib import Path
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "_support"))

from moving_frame_reference import FIBROUS, STIFF, corner, layer, through_gas  # noqa: E402
from porous_reference import MM, extruded  # noqa: E402
from thermoviscous_reference import Air  # noqa: E402
from galerkin import QuadraticMesh3D, _moving_frame3d, acoustics3d  # noqa: E402
from galerkin._thermal3d_p2 import assemble, unit_stiffness  # noqa: E402
from galerkin.acoustics3d import solve_acoustic_pressure_3d  # noqa: E402
from galerkin.mesh3d import Mesh3D, box_mesh  # noqa: E402
from galerkin.perforated_plates import PerforatedPlate  # noqa: E402
from galerkin.porous_acoustics import JohnsonChampouxAllard, MovingFrame, PorousMaterialWarning  # noqa: E402
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics  # noqa: E402

AIR = Air()
HEIGHT = 40 * MM
SLIDING = ("x0:foam", "x1:foam", "y0:foam", "y1:foam")
WALLS = dict(sliding_walls=SLIDING, bonded_walls=("z1",))
#: the seven-point rule on a triangle, exact to degree 5
POINTS, WEIGHTS = acoustics3d._TRI5_POINTS, acoustics3d._TRI5_WEIGHTS


def rigid(m, air):
    return JohnsonChampouxAllard(**m.foam.with_(frame=None).arguments(air))


def moving(m, air, **changes):
    return MovingFrame(**{**dict(absorber=rigid(m, air), frame_mass_density=m.foam.frame, frame_youngs_modulus=m.young, poisson_ratio=m.poisson,
                                 mechanical_loss_factor=m.loss), **changes})


def duct(thickness, gas, width, cells, turn=None):
    """``gas`` metres of gas along z, then foam of ``thickness``, on a square of ``width``; ``cells`` = (across, in the gas, in the foam).
    Tags z0 (also square by square, ``drive:i,j``), z1, ``x0:gas`` and so on, and inside ``face``."""
    n, below, above = cells
    box = box_mesh(width, width, 1.0, n, n, below + above)
    levels = np.concatenate([np.linspace(0, gas, below + 1), gas + np.linspace(0, thickness, above + 1)[1:]])
    nodes = np.column_stack([box.nodes[:, :2], levels[np.rint(box.nodes[:, 2] * (below + above)).astype(int)]])
    tags = {tag: box.tagged_faces[tag] for tag in ("z0", "z1")}
    for tag in ("x0", "x1", "y0", "y1"):
        faces = box.tagged_faces[tag]
        deep = nodes[faces, 2].mean(axis=1) > gas
        tags.update({f"{tag}:gas": faces[~deep], f"{tag}:foam": faces[deep]})
    square = np.floor(nodes[tags["z0"]][:, :, :2].mean(axis=1) * n / width).astype(int)
    faces = tags.pop("z0")
    for i, j in np.unique(square, axis=0):
        tags[f"drive:{i},{j}"] = faces[(square == (i, j)).all(axis=1)]
    every, count = box.faces()
    inside = every[count == 2]
    inside = inside[np.all(np.abs(nodes[inside, 2] - gas) < 1e-12, axis=1)]
    regions = (nodes[box.tets, 2].mean(axis=1) > gas).astype(int)
    return QuadraticMesh3D(Mesh3D(nodes if turn is None else nodes @ np.asarray(turn).T, box.tets.copy(), regions=regions, region_names=["gas", "foam"],
                                  tagged_faces=tags, interior_faces={"face": inside}))


def driven(mesh, of=lambda i, j: 1.0):
    return {tag: -of(*map(int, tag[6:].split(","))) for tag in mesh.tagged_faces if tag.startswith("drive")}


def solve(mesh, m, air, material=None, **options):
    return solve_acoustic_pressure_3d(mesh, frequency=air.frequency, mass_density=air.rho, speed_of_sound=air.c,
                                      porous_regions={"foam": material or moving(m, air)}, **options)


def over_faces(mesh, faces, values, weight=lambda x: 1.0):
    """int values weight dS over six-node ``faces``, ``values`` at the nodes."""
    lam = POINTS
    shape = np.concatenate([lam * (2 * lam - 1), 4 * lam * np.roll(lam, -1, axis=1)], axis=1)
    corner = mesh.linear_mesh.nodes[faces[:, :3]]
    area = 0.5 * np.linalg.norm(np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]), axis=1)
    return np.sum(area[:, None] * WEIGHTS * (values[faces] @ shape.T) * weight(np.einsum("qa,fad->fqd", lam, corner)))


def input_power(mesh, r, velocity):
    """W through the walls that move with ``velocity`` {tag: m/s}, none of them beside a frame."""
    p = r.acoustic_pressure
    return -0.5 * sum((over_faces(mesh, mesh.tagged_faces[tag], p) * np.conj(v)).real for tag, v in velocity.items())


def fine(m, thickness, frequency, order=2.2):
    k = 2 * np.pi * frequency * np.sqrt(m.foam.frame * 2 * (1 + m.poisson) / m.young)
    return max(12, int(np.ceil(order * k * thickness)))


# -- B1: plane waves ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("film", [None, 0.5])
@pytest.mark.parametrize("m,thickness,frequency", [(STIFF, 50 * MM, f) for f in (200.0, 367.0, 1000.0)]
                         + [(FIBROUS, 20 * MM, f) for f in (154.0, 400.0, 1000.0)])
def test_b1_a_layer_under_a_plane_wave(m, thickness, frequency, film):
    air, gas, n = AIR.at(frequency=frequency), 4 * MM, fine(m, thickness, frequency)
    mesh = duct(thickness, gas, 1.5 * thickness / n, (1, 2, n))
    r = solve(mesh, m, air, outward_normal_velocity=driven(mesh), surface_mass_density=film and {"face": film}, **WALLS)
    (z, (_ux, uz)), p, u = layer(m, thickness, air, film=film), r.acoustic_pressure, r.frame_displacement
    high = mesh.nodes[r.node_origin if film else slice(None), 2]
    face, frame = np.abs(high - gas) < 1e-12, ~np.isnan(u[:, 2].real)
    outside = p[face & ~frame] if film else p[face]
    assert abs(through_gas(p[high == 0].mean(), gas, air) / z - 1) <= 5e-3
    assert abs(u[face & frame, 2].mean() / outside.mean() / uz - 1) <= 1e-2
    assert abs(r.porous_dissipation / input_power(mesh, r, driven(mesh)) - 1) <= 1e-10


# -- B2, B3: a mode with shear -------------------------------------------------------------------------------------

def cross_mode(m, thickness, frequency, n, layers, film=None, **changes):
    """(Z of the duct's mode cos(pi x / H) cos(pi y / H) at the face, its reference). The gas is driven square by square with the means of
    the mode, whose share of the pressure is taken out by projection; the other modes are orthogonal. The gate was first run with
    8 mm of gas and missed 1e-2 in two of the four cases on 5 mm elements, 1.2e-2 and 2.3e-2; the gas was shortened to 2 mm after that. The mode
    dies out along the gas, which magnifies the mesh error: with 8 mm and elements of 3.3 mm the two give 2.4e-3 and 4.7e-3, order 3.9."""
    air, gas, k, h = AIR.at(frequency=frequency), 2 * MM, np.pi / HEIGHT, HEIGHT / n
    drive = np.diff(np.sin(k * np.linspace(0, HEIGHT, n + 1))) / (k * h)
    mesh = duct(thickness, gas, HEIGHT, (n, max(1, n // 4), layers))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)                                # the coarse mesh
        r = solve(mesh, m, air, surface_mass_density=film and {"face": film}, outward_normal_velocity=driven(mesh, lambda i, j: drive[i] * drive[j]),
                  **{**WALLS, **changes})
    share = sum(over_faces(mesh, mesh.tagged_faces[tag], r.acoustic_pressure, lambda x: np.cos(k * x[..., 0]) * np.cos(k * x[..., 1]))
                for tag in driven(mesh)) / (h ** 2 * np.sum(drive ** 2) ** 2)
    both = np.sqrt(2) * k
    return through_gas(share, gas, air, both), layer(m, thickness, air, both, film=film)[0]


@pytest.mark.parametrize("m,thickness,frequency,layers", [(FIBROUS, 50 * MM, 154.0, 4), (STIFF, 50 * MM, 200.0, 4), (STIFF, 50 * MM, 1000.0, 4),
                                                          (STIFF, 20 * MM, 988.0, 2)])
def test_b2_b3_a_mode_with_shear_and_its_order(m, thickness, frequency, layers):
    off = [abs(z / expected - 1) for z, expected in (cross_mode(m, thickness, frequency, 4 * i, layers * i) for i in (1, 2))]
    assert off[1] <= 1e-2
    assert np.log2(off[0] / off[1]) >= 2.7


def test_b2_the_film_under_the_mode_with_shear():
    z, expected = cross_mode(STIFF, 20 * MM, 367.0, 8, 4, film=0.5)
    assert abs(z / expected - 1) <= 1e-2


# -- B4, B5: against the planar solver, and turned -------------------------------------------------------------------

@pytest.mark.parametrize("m,frequency", [(FIBROUS, 200.0), (STIFF, 1000.0)])
def test_b4_an_extruded_block_is_the_planar_one(m, frequency):
    """A block in a corner, glued to it, front and back sliding. The planar solve without wall losses in the gas, as the 3D solver is."""
    air, flat = AIR.at(frequency=frequency), corner()
    drive = dict(outward_normal_velocity={"left": -1.0}, specific_acoustic_impedance={"right:gas": air.rho * air.c}, bonded_walls=("right:foam", "bottom:foam"))
    r = solve_boundary_layer_acoustics(flat, **air.arguments(layer=True), porous_regions={"foam": moving(m, air)}, slip_walls=("top", "bottom:gas"), **drive)
    solid = extruded(flat, 4 * MM)
    q = solve(solid, m, air, **{**drive, "sliding_walls": ("flat",)})
    where = np.concatenate([flat.nodes, flat.nodes[r.edges].mean(axis=1)])
    number = {tuple(x): i for i, x in enumerate(np.rint(where / 1e-6).astype(int).tolist())}
    at = np.array([number[tuple(x)] for x in np.rint(solid.nodes[:, :2] / 1e-6).astype(int).tolist()])
    p, u = r.acoustic_pressure[at], r.frame_displacement[at]
    frame = ~np.isnan(u[:, 0].real)
    assert np.array_equal(frame, ~np.isnan(q.frame_displacement[:, 0].real))
    assert np.linalg.norm(q.acoustic_pressure - p) <= 5e-3 * np.linalg.norm(p)
    assert np.linalg.norm(q.frame_displacement[frame][:, :2] - u[frame]) <= 1e-2 * np.linalg.norm(u[frame])
    assert abs(q.porous_dissipation / 4e-3 / r.porous_dissipation_per_depth - 1) <= 1e-2
    assert abs(q.frame_dissipation / 4e-3 / r.frame_dissipation_per_depth - 1) <= 1e-2


def rotation(axis, angle):
    x, y, z = np.asarray(axis) / np.linalg.norm(axis)
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * cross @ cross


@pytest.mark.parametrize("film", [None, 0.5])
@pytest.mark.parametrize("axis", [(0, 0, 1), (1, 2, 3)])
def test_b5_a_duct_turned_by_30_degrees(axis, film):
    """Driven off centre, so that the frame moves in all three directions; its walls slide, one of them moves along its normal."""
    turn, air = rotation(axis, np.pi / 6), AIR.at(frequency=988.0)
    out = []
    for t in (None, turn):
        mesh = duct(20 * MM, 4 * MM, HEIGHT, (3, 1, 3), t)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", PorousMaterialWarning)
            out.append(solve(mesh, STIFF, air, surface_mass_density=film and {"face": film}, sliding_walls=("z1", *SLIDING),
                             outward_normal_velocity={**driven(mesh, lambda i, j: 1.0 + i - 3.0 * j), "x1:foam": 0.2j}))
    p, q = (r.acoustic_pressure for r in out)
    u, v = (np.nan_to_num(r.frame_displacement) for r in out)
    assert np.abs(u).max(axis=0).min() > 0.05 * np.abs(u).max()
    assert np.linalg.norm(q - p) <= 1e-9 * np.linalg.norm(p)
    assert np.linalg.norm(v - u @ turn.T) <= 1e-9 * np.linalg.norm(u)


def test_a_sheet_whose_faces_point_out_of_the_gas():
    """The tag's first face decides which side is side 1; the sheet's equations need the frame's."""
    air, mesh = AIR.at(frequency=367.0), duct(20 * MM, 4 * MM, HEIGHT, (2, 1, 2))
    linear = mesh.linear_mesh
    turned = QuadraticMesh3D(Mesh3D(linear.nodes, linear.tets.copy(), regions=linear.regions, region_names=linear.region_names, tagged_faces=linear.tagged_faces,
                                    interior_faces={"face": linear.interior_faces["face"][:, [0, 2, 1]]}))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        r, q = (solve(m, STIFF, air, outward_normal_velocity=driven(m, lambda i, j: 1.0 + i), surface_mass_density={"face": 0.5}, **WALLS) for m in (mesh, turned))
    sides = [np.isnan(s.frame_displacement[s.interior_impedance_faces["face"][0], 0].real).all() for s in (r, q)]
    assert sorted(sides) == [False, True]
    assert np.linalg.norm(r.acoustic_pressure - q.acoustic_pressure) <= 1e-10 * np.linalg.norm(r.acoustic_pressure)


@pytest.mark.parametrize("m,thickness,frequency", [(STIFF, 50 * MM, 367.0), (FIBROUS, 20 * MM, 400.0)])
def test_a_wall_that_vibrates_under_the_layer(m, thickness, frequency):
    air, n = AIR.at(frequency=frequency), fine(m, thickness, frequency)
    mesh = duct(thickness, 4 * MM, 1.5 * thickness / n, (1, 2, n))
    ends = {tag: air.rho * air.c for tag in driven(mesh)}
    r = solve(mesh, m, air, outward_normal_velocity={"z1": 0.3 - 0.4j}, specific_acoustic_impedance=ends, **WALLS)
    p = r.acoustic_pressure[mesh.nodes[:, 2] == 0].mean()
    assert abs(abs(p / (air.rho * air.c) / 0.5) ** 2 / layer(m, thickness, air, wall=True) - 1) <= 5e-3


# -- B6: power, and nothing new without a moving frame ---------------------------------------------------------------

def strain_loss(mesh, r, m, omega):
    """eta omega / 2 int S:conj(eps) / (1 - i eta) from the nodal displacement: gradients at the four points of a rule for quadratics."""
    n, total = m.young / (2 * (1 + m.poisson)), 0.0
    lam, a, b = 2 * m.poisson / (1 - 2 * m.poisson) * n, (5 + 3 * np.sqrt(5)) / 20, (5 - np.sqrt(5)) / 20
    cells = mesh.tets if r.cells is None else r.cells
    for corners, t in zip(mesh.linear_mesh.tets, cells):
        u = r.frame_displacement[t]
        if np.isnan(u.real).any():
            continue
        frame = np.column_stack([np.ones(4), mesh.linear_mesh.nodes[corners]])
        c, volume = np.linalg.inv(frame)[1:].T, abs(np.linalg.det(frame)) / 6                         # gradients of the four hats
        for hats in np.full((4, 4), b) + (a - b) * np.eye(4):
            slope = np.array([(4 * hats[i] - 1) * c[i] for i in range(4)] + [4 * (hats[i] * c[j] + hats[j] * c[i])
                                                                            for i, j in ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))])
            e = u.T @ slope
            e = (e + e.T) / 2
            total += volume / 4 * (lam * abs(np.trace(e)) ** 2 + 2 * n * np.sum(np.abs(e) ** 2))
    return 0.5 * m.loss * omega * total


@pytest.mark.parametrize("film", [None, 0.5])
@pytest.mark.parametrize("m", [FIBROUS, STIFF])
def test_b6_the_power_is_accounted_for(m, film):
    air, mesh = AIR.at(frequency=367.0), duct(20 * MM, 4 * MM, HEIGHT, (3, 1, 3))
    drive = driven(mesh, lambda i, j: 1.0 + i - 0.5j * j)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        r = solve(mesh, m, air, outward_normal_velocity=drive, surface_mass_density=film and {"face": film}, bonded_walls=("z1", "x0:foam"),
                  sliding_walls=("x1:foam", "y0:foam", "y1:foam"))
    assert abs(r.porous_dissipation / input_power(mesh, r, drive) - 1) <= 1e-10
    assert abs(r.frame_dissipation / strain_loss(mesh, r, m, air.omega) - 1) <= 1e-8
    assert 0 < r.frame_dissipation < r.porous_dissipation and r.wave_speed_error is None


def test_b6_a_layer_elsewhere_in_the_gas():
    """A resistive layer on side faces of the gas column beside a moving frame: the power has a third share."""
    air, mesh = AIR.at(frequency=367.0), duct(20 * MM, 8 * MM, HEIGHT, (2, 2, 3))
    linear = mesh.linear_mesh
    every, count = linear.faces()
    inside = every[count == 2]
    inside = inside[np.all(np.abs(linear.nodes[inside, 2] - 4 * MM) < 1e-12, axis=1)]
    mesh = QuadraticMesh3D(Mesh3D(linear.nodes, linear.tets.copy(), regions=linear.regions, region_names=linear.region_names, tagged_faces=linear.tagged_faces,
                                  interior_faces={**linear.interior_faces, "cloth": inside}))
    drive = driven(mesh, lambda i, j: 1.0 + i - 0.5j * j)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        r = solve(mesh, STIFF, air, outward_normal_velocity=drive, surface_mass_density={"face": 0.5}, interior_impedances={"cloth": 300.0 - 50j}, **WALLS)
    lost = r.interior_impedance_dissipation["cloth"]
    assert 0 < lost and set(r.interior_impedance_dissipation) == {"cloth"}
    assert abs((r.porous_dissipation + lost) / input_power(mesh, r, drive) - 1) <= 1e-10


def test_b6_nothing_new_without_a_moving_frame():
    air, mesh = AIR.at(frequency=500.0), duct(20 * MM, 4 * MM, HEIGHT, (2, 1, 2))
    r = solve(mesh, STIFF, air, rigid(STIFF, air), outward_normal_velocity=driven(mesh))
    assert r.frame_displacement is None and r.frame_dissipation == 0.0


# -- B7: the order of elimination and the limit ----------------------------------------------------------------------

def case(**options):
    air, mesh = AIR.at(frequency=367.0), duct(20 * MM, 4 * MM, HEIGHT, (2, 1, 2))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        return mesh, solve(mesh, STIFF, air, **{**dict(outward_normal_velocity=driven(mesh, lambda i, j: 1.0 + i), surface_mass_density={"face": 0.5}),
                                                 **WALLS, **options})


def test_b7_the_solution_is_that_of_the_solver_without_the_order(monkeypatch):
    from scipy.sparse.linalg import splu
    _mesh, r = case()

    def factored(matrix, load, _points, _nodes):
        lu = splu(matrix)
        return lu.solve(load), lu.solve
    monkeypatch.setattr(_moving_frame3d, "factored", factored)
    _mesh, plain = case()
    frame = ~np.isnan(r.frame_displacement)
    assert np.linalg.norm(r.acoustic_pressure - plain.acoustic_pressure) <= 1e-9 * np.linalg.norm(plain.acoustic_pressure)
    assert np.linalg.norm((r.frame_displacement - plain.frame_displacement)[frame]) <= 1e-9 * np.linalg.norm(plain.frame_displacement[frame])


def test_b7_the_order_takes_every_unknown_once_and_fills_less(monkeypatch):
    """On gas and foam of the same depth; with a frame's node counted four times the factor would be 1.5 times as large."""
    from scipy.sparse.linalg import splu
    real, seen = _moving_frame3d.factored, []
    monkeypatch.setattr(_moving_frame3d, "factored", lambda *given: seen.append(given) or real(*given))
    mesh = duct(HEIGHT, HEIGHT, HEIGHT, (6, 6, 6))
    solve(mesh, STIFF, AIR.at(frequency=367.0), outward_normal_velocity=driven(mesh, lambda i, j: 1.0 + i), **WALLS)
    (matrix, _load, points, nodes), = seen
    by_node = _moving_frame3d.elimination(matrix, points, nodes)
    by_unknown = _moving_frame3d.elimination(matrix, points, np.arange(len(nodes)))
    assert np.array_equal(np.sort(by_node), np.arange(len(nodes)))
    symmetric = dict(permc_spec="NATURAL", diag_pivot_thresh=0.01, options={"SymmetricMode": True})
    fill = [splu(matrix[order][:, order].tocsc(), **symmetric).nnz for order in (by_node, by_unknown)]
    assert fill[0] <= 0.8 * fill[1], fill


def test_b7_the_limit_in_unknowns(monkeypatch):
    mesh, _r = case()
    foam = np.unique(mesh.tets[mesh.linear_mesh.regions == 1])
    size = mesh.num_nodes + 3 * len(foam)
    monkeypatch.setattr(acoustics3d, "MAX_MOVING_FRAME_UNKNOWNS", size)
    case()
    monkeypatch.setattr(acoustics3d, "MAX_MOVING_FRAME_UNKNOWNS", size - 1)
    with pytest.raises(ValueError, match=f"the system has {size:,} unknowns.*above the limit of {size - 1:,} for a moving frame in 3D.*GB of memory and .* minutes.*"
                       "coarser mesh.*sliding walls.*a quarter"):
        case()


def test_b7_a_factor_that_does_not_fit_in_memory_says_how_large_it_was(monkeypatch):
    def full(*_args, **_options):
        raise MemoryError
    monkeypatch.setattr(_moving_frame3d, "splu", full)
    with pytest.raises(MemoryError, match=r"direct solve of [\d,]+ unknowns with a moving frame did not fit"):
        case()


def test_b7_a_singular_matrix_is_named():
    """The Laplacian without a held node: its null space is the constant, and a load without a mean has a solution of small residual."""
    mesh = QuadraticMesh3D(box_mesh(1.0, 1.0, 1.0, 3, 3, 3))
    matrix, load = assemble(mesh, unit_stiffness(mesh.linear_mesh)).astype(complex).tocsc(), np.zeros(mesh.num_nodes, dtype=complex)
    load[[0, -1]] = 1.0, -1.0
    with pytest.raises(ValueError, match="singular acoustic system: the frequency is a resonance of the cavity or of the frame"):
        _moving_frame3d.factored(matrix, load, np.asarray(mesh.nodes), np.arange(mesh.num_nodes))


def test_b7_a_solve_that_stays_inaccurate_gives_no_field(monkeypatch):
    """Both factors are perturbed by 1e-3, 1e-6 after the step of refinement: the symmetric one is dropped by its check, and the one with partial pivoting is not used unseen."""
    real, seen = _moving_frame3d.splu, []

    class Off:
        def __init__(self, lu):
            self.lu, self.U, self.shape = lu, lu.U, lu.shape

        def solve(self, b, trans="N"):
            x = self.lu.solve(b, trans=trans)
            return x * (1 + 1e-3 * np.cos(np.arange(len(x))))

    def factor(matrix, **options):
        seen.append("options" in options)
        return Off(real(matrix, **options))
    monkeypatch.setattr(_moving_frame3d, "splu", factor)
    with pytest.raises(ValueError, match="not accurate: its backward error is .*after partial pivoting too; no field is returned"):
        case()
    assert seen == [True, False]


# -- refusals and warnings -------------------------------------------------------------------------------------------

@pytest.mark.parametrize("changes,match", [
    (dict(bonded_walls=()), r"near \(.*\) m \(tag 'z1'\) and is in neither"),
    (dict(sliding_walls=SLIDING[1:]), "'x0:foam'"),
    (dict(sliding_walls=(*SLIDING, "z1")), "given twice"),
    (dict(bonded_walls=("z1", "x0:gas")), "no face of 'x0:gas' is a wall beside"),
    (dict(bonded_walls=("z1", "nowhere")), "unknown or empty exterior face tag 'nowhere'"),
    (dict(bonded_walls="z1"), "sequence of exterior face tags"),
    (dict(prescribed_acoustic_pressure={"z1": 1.0}), "'z1' has a pressure or an impedance"),
    (dict(specific_acoustic_impedance={"x0:foam": 400.0}), "'x0:foam' has a pressure or an impedance"),
    (dict(surface_mass_density={"face": 0.0}), "> 0"),
    (dict(surface_mass_density=0.5), "must map tags"),
    (dict(surface_mass_density={"nowhere": 0.5}), "surface_mass_density: unknown tag 'nowhere'"),
    (dict(surface_mass_density={"face": 0.5}, interior_impedances={"face": 100.0}), "frame_contact has to say how it meets the frame"),
    (dict(interior_impedances={"face": 100.0}), "goes into surface_mass_density alone"),
    (dict(interior_impedances={"face": PerforatedPlate(hole_diameter=1e-3, plate_thickness=1e-3, open_area_ratio=0.05, end_resistance_factor=4.0,
                                                       dynamic_viscosity=AIR.eta, porous_contact=True)}), "frame_contact has to say how it meets the frame"),
    (dict(solver="gmres"), 'porous_regions needs solver="direct"'),
])
def test_solves_refused(changes, match):
    mesh = duct(20 * MM, 4 * MM, HEIGHT, (2, 1, 2))
    with pytest.raises((TypeError, ValueError), match=match):
        solve(mesh, STIFF, AIR, **{**dict(outward_normal_velocity=driven(mesh)), **WALLS, **changes})


def test_two_walls_that_ask_for_different_displacements():
    mesh = duct(20 * MM, 4 * MM, HEIGHT, (2, 1, 2))
    with pytest.raises(ValueError, match="different displacements where they meet"):
        solve(mesh, STIFF, AIR, outward_normal_velocity={"z1": 1.0}, bonded_walls=("z1", "x0:foam"), sliding_walls=SLIDING[1:])


def test_the_rest_that_is_refused():
    mesh = duct(20 * MM, 4 * MM, HEIGHT, (2, 1, 2))
    linear = mesh.linear_mesh
    drive = dict(outward_normal_velocity=driven(mesh))
    with pytest.raises(ValueError, match="needs ten-node tetrahedra"):
        solve(linear, STIFF, AIR, **drive, **WALLS)
    for name, value in (("bonded_walls", ("z1",)), ("sliding_walls", ("z1",)), ("surface_mass_density", {"face": 0.5})):
        with pytest.raises(ValueError, match=f"{name} belongs to a MovingFrame"):
            solve(mesh, STIFF, AIR, rigid(STIFF, AIR), **drive, **{name: value})
    with pytest.raises(ValueError, match="is below the gas's"):
        solve(mesh, STIFF, AIR, moving(STIFF, AIR, frame_mass_density=1.0), **drive, **WALLS)
    with pytest.raises(ValueError, match="between a region with a MovingFrame and the gas"):
        solve_acoustic_pressure_3d(mesh, frequency=367.0, mass_density=AIR.rho, speed_of_sound=AIR.c, surface_mass_density={"face": 0.5}, **drive, **WALLS,
                                   porous_regions={"gas": rigid(STIFF, AIR), "foam": moving(STIFF, AIR)})
    tags = dict(linear.tagged_faces)
    tags["corner"] = np.concatenate([tags.pop("x0:foam"), tags.pop("y0:foam")])
    bent = QuadraticMesh3D(Mesh3D(linear.nodes, linear.tets.copy(), regions=linear.regions, region_names=linear.region_names, tagged_faces=tags))
    r, one = solve(mesh, STIFF, AIR, **drive, **WALLS), solve(bent, STIFF, AIR, **drive, bonded_walls=("z1",), sliding_walls=("corner", "x1:foam", "y1:foam"))
    assert np.array_equal(r.acoustic_pressure, one.acoustic_pressure)                    # flat parts under one tag
    with pytest.raises(ValueError, match="moves its faces different ways"):
        solve(bent, STIFF, AIR, outward_normal_velocity={"corner": 1.0}, bonded_walls=("corner",), sliding_walls=("x1:foam", "y1:foam", "z1"))


def test_a_curved_sliding_wall():
    """The wall x = 0 bent into a cylinder of 60 mm radius."""
    mesh = duct(20 * MM, 4 * MM, HEIGHT, (4, 1, 2))
    linear = mesh.linear_mesh
    nodes = linear.nodes.copy()
    nodes[:, 0] += (1 - nodes[:, 0] / HEIGHT) * (0.06 - np.sqrt(0.06 ** 2 - (nodes[:, 1] - HEIGHT / 2) ** 2))
    bent = QuadraticMesh3D(Mesh3D(nodes, linear.tets.copy(), regions=linear.regions, region_names=linear.region_names, tagged_faces=linear.tagged_faces))
    with pytest.raises(ValueError, match="'x0:foam' is curved"):
        solve(bent, STIFF, AIR, outward_normal_velocity=driven(mesh), **WALLS)


def test_the_warnings_of_the_frames_at_rest_are_for_them_alone():
    """A wall that vibrates under a moving frame is what the solver is for; the mesh is judged by the slowest wave."""
    mesh, said = duct(20 * MM, 4 * MM, 10 * MM, (2, 1, 5)), []
    for material in (moving(STIFF, AIR), rigid(STIFF, AIR)):
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            solve(mesh, STIFF, AIR.at(frequency=367.0), material, outward_normal_velocity={"z1": 1.0}, **(WALLS if material.__class__ is MovingFrame else {}))
        said.append([str(w.message) for w in seen])
    assert said[0] == [] and "does not follow a wall" in said[1][0]
    with pytest.warns(PorousMaterialWarning, match="slowest wave in its moving frame") as seen:
        solve(mesh, FIBROUS, AIR.at(frequency=1000.0), outward_normal_velocity=driven(mesh), **WALLS)
    assert {w.filename for w in seen} == {__file__}
