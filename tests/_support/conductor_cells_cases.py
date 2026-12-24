# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Sheets, strips, foils and tubes with known losses, for the acceptance tests of the conductor loss estimate (unshipped test support).

Every case gives (true relative error of the loss, the estimated excess, the messages of the solver's warnings about its cells).
"""
import warnings

import numpy as np
from scipy.special import iv, ivp, kv, kvp

from galerkin.eddy_current3d import Conductor, ConductorLossWarning, SkinDepthWarning, solve_eddy_current_3d
from galerkin.mesh3d import Mesh3D, box_mesh

SIGMA, MU, THICK = 5.8e7, 4e-7 * np.pi, 1e-3


def solved(mesh, metal, skin, **given):
    omega = 2 / (MU * SIGMA * skin ** 2)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve_eddy_current_3d(mesh, angular_frequency=omega, electrical_conductivity=metal * SIGMA, **given)
    return result, [w.message for w in caught if issubclass(w.category, (ConductorLossWarning, SkinDepthWarning))], omega


def tagged(nodes, tets, sizes):
    """A mesh of the box from the origin to ``sizes`` with the tags of ``box_mesh``."""
    mesh = Mesh3D(nodes, tets)
    faces = mesh.outward_boundary_faces()
    corner = mesh.nodes[faces]
    tags = {f"{'xyz'[a]}{end}": faces[np.all(np.abs(corner[:, :, a] - end * sizes[a]) < 1e-9 * max(sizes), axis=1)] for a in range(3) for end in (0, 1)}
    assert sum(map(len, tags.values())) == len(faces)
    return Mesh3D(mesh.nodes, mesh.tets, tagged_faces=tags)


def warped(*lines):
    """``box_mesh`` with the given coordinates of its planes along x, y and z."""
    lines = [np.asarray(line, dtype=float) for line in lines]
    mesh = box_mesh(1.0, 1.0, 1.0, *(len(line) - 1 for line in lines))
    place = [np.rint(mesh.nodes[:, a] * (len(line) - 1)).astype(int) for a, line in enumerate(lines)]
    return Mesh3D(np.column_stack([line[i] for line, i in zip(lines, place)]), mesh.tets, tagged_faces=mesh.tagged_faces)


def five(cells, sizes):
    """Blocks of five tetrahedra, mirrored from block to block."""
    nx, ny, nz = cells
    grid = np.stack(np.meshgrid(*(np.linspace(0, s, n + 1) for s, n in zip(sizes, cells)), indexing="ij"), axis=-1).reshape(-1, 3)
    shapes = ("000 100 010 001", "110 100 010 111", "101 100 001 111", "011 010 001 111", "100 010 001 111")
    tets = [[((i + (int(v[0]) ^ ((i + j + k) % 2))) * (ny + 1) + j + int(v[1])) * (nz + 1) + k + int(v[2]) for v in shape.split()]
            for i in range(nx) for j in range(ny) for k in range(nz) for shape in shapes]
    return tagged(grid, np.array(tets), sizes)


def sheet(mesh, depths, area, turn=None):
    """A sheet between z = 1 and 2 mm in a box 3 mm high, field along x, current along y, ``depths`` skin depths thick; the closed form in z.
    ``turn``: a rotation of the whole case."""
    d, skin = THICK, THICK / depths
    k, z = (1 + 1j) / skin, np.linspace(-d / 2, d / 2, 4001)
    edge = np.sinh(k * d / 2) + k * np.cosh(k * d / 2) * d
    height = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
    turn = np.eye(3) if turn is None else turn
    mesh = Mesh3D(mesh.nodes @ turn.T, mesh.tets, tagged_faces=mesh.tagged_faces)

    def wall(p):
        return np.outer((p @ turn)[:, 2] / (1.5 * d) - 1 + 0j, turn[:, 1])
    result, said, omega = solved(mesh, (height > d) & (height < 2 * d), skin, flux_walls=("y0", "y1", "z0", "z1"), wall_vector_potential=wall)
    exact = 0.5 * SIGMA * omega ** 2 * np.trapezoid(np.abs(np.sinh(k * z) / edge) ** 2, z) * area
    return result.dissipated_power[-1] / exact - 1, float(result.loss_excess[-1]), said


def structured(through, length, depths):
    """``through`` cells of six tetrahedra through the sheet, ``length`` thicknesses long along the current."""
    d = THICK
    return sheet(box_mesh(d, 2 * length * d, 3 * d, 2, 2, 3 * through), depths, 2 * length * d * d)


def irregular(seed, depths=None):
    """The registered draws: (thickness in skin depths, *the case) of a meshloom mesh with cells of 0.3 to 3 thicknesses, turned in space."""
    from simcase.geometry_engine3d import build_mesh3d
    q = np.random.default_rng(77000 + seed)
    thick = float(np.exp(q.uniform(np.log(0.05), 0))) if depths is None else q.uniform(*depths)
    size = float(np.exp(q.uniform(np.log(0.3), np.log(3))))
    side = round(min(max(3.0, 2.5 * size) if size > 1 else 2.0, 6.0), 3)
    plane = {"xmin": 0, "xmax": side, "ymin": 0, "ymax": side}
    mesh = build_mesh3d({"openphysics": "0.3", "name": "s", "materials": {"air": {}, "cu": {}}, "physics": {}, "mesh": {"element_size": f"{size:.4f} mm"},
                         "geometry": {"version": 1, "components": {"c": {
                             "dimension": "3d", "length_unit": "mm", "domain": {**plane, "zmin": 0, "zmax": 3}, "background": {"material": "air"},
                             "features": [{"name": "sheet", "type": "box", **plane, "zmin": 1, "zmax": 2, "material": "cu"}]}}}}).mesh
    nodes = np.asarray(mesh.nodes) * (3 * THICK / np.ptp(np.asarray(mesh.nodes)[:, 2]))
    turn = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))[0]
    turn *= np.sign(np.linalg.det(turn))
    return (thick, *sheet(tagged(nodes, np.asarray(mesh.tets), [side * THICK, side * THICK, 3 * THICK]), thick, (side * THICK) ** 2, turn))


def bar(width, thick, skin, across, through, length, long, own=False, fine=False):
    """W per metre (per squared ampere with ``own``) of a bar with its current along y, in a field across its width or carrying its own."""
    a, b, layers = 2 * width, max(2 * width, 3 * thick) if own else 2 * width, 14 if fine else 5

    def around(start, size, cells, count):
        near = min(size / cells, start / 4)
        return np.unique(np.concatenate([start - np.geomspace(start, near, count)[:-1], start + size * np.linspace(0, 1, cells + 1),
                                         start + size + np.geomspace(near, start, count)[1:]]).clip(min=0))
    x, z = around(a, width, across, 6 if not fine else layers), around(b, thick, through, layers)
    mesh = warped(x, np.linspace(0, long, max(1, round(long / length)) + 1), z)
    middle = mesh.nodes[mesh.tets].mean(axis=1)
    metal = (np.abs(middle[:, 0] - a - width / 2) < width / 2) & (np.abs(middle[:, 2] - b - thick / 2) < thick / 2)
    walls = ("x0", "x1", "y0", "y1", "z0", "z1")
    if not own:
        result, said, _ = solved(mesh, metal, skin, flux_walls=walls, wall_vector_potential=lambda p: np.outer(p[:, 0] - a - width / 2 + 0j, [0, 1, 0]))
        return result.dissipated_power[-1] / long, float(result.loss_excess[-1]), said
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=metal.astype(int), region_names=["air", "foil"])

    def end(tag):
        corner = mesh.nodes[mesh.tagged_faces[tag]]
        inside = (np.abs(corner[:, :, 0] - a - width / 2) <= width / 2 * (1 + 1e-9)) & (np.abs(corner[:, :, 2] - b - thick / 2) <= thick / 2 * (1 + 1e-9))
        return mesh.tagged_faces[tag][inside.all(axis=1)]
    result, said, _ = solved(mesh, metal, skin, flux_walls=walls, conductors=[Conductor("foil", (end("y0"), end("y1")))])
    return result.dissipated_power[0] / abs(result.current[0, 0]) ** 2 / long, float(result.loss_excess[0]), said


def compared(width, thick, skin, across, through, length, own=False):
    """``bar`` against itself with 48 cells across the width."""
    true = bar(width, thick, skin, 48, 4 if own else 3, width / 48, width / 48, own, fine=True)[0]
    loss, excess, said = bar(width, thick, skin, across, through, length, 2 * length, own)
    return loss / true - 1, excess, said


def round_wall(mode, inner, outer, skin, size, height, side=0.04, far=6e-3):
    """A tube, or a rod with ``inner`` 0, along z in an axial or a transverse field, against Bessel functions."""
    from galerkin import from_mesher
    from meshine import Circle, Domain, extrude, generate
    mm, domain = 1e3, Domain(size=far * 1e3)
    circle = [Circle((0.0, 0.0), r * mm, n=max(12, int(np.ceil(2 * np.pi * r / size)))) for r in (outer, inner) if r]
    half = side / 2 * mm
    domain.add_region("air", [(-half, -half), (half, -half), (half, half), (-half, half)], holes=circle[:1])
    domain.add_region("wall", circle[0], holes=circle[1:], size=size * mm)
    if inner:
        domain.add_region("hole", circle[1], size=max(size, inner / 3) * mm)
    flat = generate(domain, lambda middle: "outer")
    mesh = from_mesher(extrude(flat, [0.0, height * mm], {n: ["cu" if n == "wall" else "air"] for n in flat.region_names}, size=height * mm))
    metal = np.asarray(mesh.regions) == list(mesh.region_names).index("cu")
    nodes = np.asarray(mesh.nodes) / mm
    moved = tagged(nodes + [side / 2, side / 2, 0], np.asarray(mesh.tets), [side, side, height])
    mesh = Mesh3D(nodes, moved.tets, tagged_faces=moved.tagged_faces)
    k = (1 + 1j) / skin
    matrix, right = np.zeros((4, 4), complex), np.zeros(4, complex)
    axial = mode == "axial"

    def slopes(r):
        return (k * iv(0, k * r), -k * kv(0, k * r)) if axial else (k * ivp(1, k * r), k * kvp(1, k * r))
    share = 0.5 if axial else 1.0
    if inner:
        matrix[0], matrix[1] = [share * inner, -iv(1, k * inner), -kv(1, k * inner), 0], [1, -slopes(inner)[0], -slopes(inner)[1], 0]
    else:
        matrix[0, 0] = matrix[1, 2] = 1
    matrix[2], right[2] = [0, iv(1, k * outer), kv(1, k * outer), -1 / outer], share * outer
    matrix[3], right[3] = [0, *slopes(outer), 0 if axial else 1 / outer ** 2], 1
    _, first, second, away = np.linalg.solve(matrix, right)
    r = np.linspace(inner or 1e-9 * outer, outer, 4001)
    potential = first * iv(1, k * r) + (second * kv(1, k * r) if inner else 0)

    def wall(p):
        distance = np.maximum(np.hypot(p[:, 0], p[:, 1]), 1e-6)
        if axial:
            return (0.5 + away / distance ** 2)[:, None] * np.column_stack([-p[:, 1], p[:, 0], 0 * p[:, 0]])
        return np.column_stack([0 * distance, 0 * distance, p[:, 1] * (1 + away / distance ** 2) * (distance > outer)])
    sides = ("x0", "x1", "y0", "y1") + (() if axial else ("z0", "z1"))
    result, said, omega = solved(mesh, metal, skin, flux_walls=sides, wall_vector_potential=wall)
    exact = 0.5 * SIGMA * omega ** 2 * np.trapezoid(np.abs(potential) ** 2 * r, r) * (2 if axial else 1) * np.pi * height
    return result.dissipated_power[-1] / exact - 1, float(result.loss_excess[-1]), said


def drawn_bars(own):
    """The registered strips across a field (ten) and foils with their own current (five), as arguments of ``compared``."""
    q, rows = np.random.default_rng(5), []
    for _ in range(10):
        thick, skin = float(q.uniform(0.2, 1)) * 1e-3, float(np.exp(q.uniform(0, np.log(6)))) * 5e-3 / 2 * 0.6
        across, through = int(q.integers(3, 14)), int(q.integers(1, 3))
        rows.append((5e-3, thick, skin, across, through, float(np.exp(q.uniform(np.log(0.1), np.log(0.6)))) * 5e-3, False))
    if not own:
        return rows
    rows = []
    for _ in range(5):
        thick = float(q.uniform(0.2, 1)) * 1e-3
        skin = thick / float(q.uniform(0.1, 1))
        across, through = int(q.integers(4, 14)), int(q.integers(1, 3))
        rows.append((5e-3, thick, skin, across, through, float(np.exp(q.uniform(np.log(0.1), np.log(1)))) * 5e-3, True))
    return rows


def drawn_tubes():
    """The six registered tubes, as arguments of ``round_wall``."""
    q, rows = np.random.default_rng(8), []
    for k in range(6):
        thick = float(q.uniform(0.5, 2)) * 1e-3
        skin, size = thick / float(q.uniform(0.1, 1)), float(q.uniform(0.4, 2)) * thick
        rows.append((("axial", "transverse")[k % 2], 0.01 - thick, 0.01, skin, size, size * float(q.uniform(0.5, 2))))
    return rows
