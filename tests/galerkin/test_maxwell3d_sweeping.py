# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d with solver="gmres" and a matched layer (sweeping preconditioner), registered before the code.

H1: field (edge line integrals) relative 2-norm difference and |S - S_direct| at most 1e-8 against the direct solve.
H2: near a resonance a solve is refused by name or within 1e-6 of the direct field, and 1 % off it a field is returned.
Refusals, injections and the unchanged order-1 path. Order 2 without a layer is not offered (the mesh gate was missed);
two tests reach it through the module's own setup, as a cavity and as an absorbing cube. Mesh dependence, long guides, size and time are study runs
(docs/packages/galerkin/maxwell3d.md).
"""
import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as sla

import galerkin.maxwell3d as maxwell3d
import test_maxwell3d as tm
import test_maxwell3d_pml as tp
from galerkin import _maxwell3d_sweeping as sweeping
from galerkin._cavity_common import wall_mass
from galerkin.core.spaces import EdgeSpace3D
from galerkin.edge3d import assemble_curlcurl_3d, assemble_edge_mass_3d
from galerkin.maxwell3d import PMLBox, scattering_matrix_3d, solve_time_harmonic_electric_field_3d
from galerkin.mesh3d import Mesh3D, box_mesh

FC = tm.C0/(2*tm.A)
ITERATION_CAP = 9                    # 7 measured on two kernels; 11 without the stretching, 17 conjugated, 35 with the sign wrong
OPEN = ["x0", "x1", "y0", "y1", "z1"]


def _with_port(mesh, centre):
    """The 0.02 x 0.01 m port round (centre, centre) in the plane z = 0; the rest of that plane is a conductor."""
    tags = dict(mesh.tagged_faces)
    face = np.asarray(tags["z0"])
    x = mesh.nodes[face].mean(axis=1)
    inside = (abs(x[:, 0] - centre) < 0.01) & (abs(x[:, 1] - centre) < 0.005)
    tags["port"], tags["z0"] = face[inside], face[~inside]
    return Mesh3D(mesh.nodes, mesh.tets, tagged_faces=tags)


def _open_cube(inner=0.02, thickness=0.01, h=0.005):
    width = inner + 2*thickness
    n, depth = round(width/h), round((inner + thickness)/h)
    rate = -3*tm.C0*np.log(1e-3)/(2*thickness)
    layer = PMLBox(lower_corner_position=(thickness, thickness, 0.0),
                   upper_corner_position=(thickness + inner, thickness + inner, inner),
                   pml_thickness={side: thickness for side in OPEN}, pml_absorption_rate={side: rate for side in OPEN})
    return _with_port(box_mesh(width, width, inner + thickness, n, n, depth), width/2), dict(
        frequency=1.5*FC, relative_permittivity=1.0, port_faces=["port"], pml=layer)


def _ended_guide(m, order):
    return tp.mesh(m), dict(frequency=tp.F, relative_permittivity=1.0, port_faces=["z0"], pml=tp.layer(1e-3),
                            element_order=order)


def _uneven_guide():
    """Interior nodes of the ended guide in front of the layer moved by up to a fifth of a cell."""
    mesh, kwargs = _ended_guide(3, 2)
    moved = np.random.default_rng(0).uniform(-1, 1, (mesh.num_nodes, 3))
    moved *= 0.2*tp.A/6/np.maximum(np.linalg.norm(moved, axis=1), 1.0)[:, None]
    moved[np.unique(mesh.boundary_faces())] = 0.0
    moved[mesh.nodes[:, 2] > tp.L - 1e-9] = 0.0
    return Mesh3D(mesh.nodes + moved, mesh.tets, tagged_faces=mesh.tagged_faces), kwargs


def _slab_guide():
    """The ended guide with a lossy slab between z = 0.01 and 0.03 m."""
    mesh, kwargs = _ended_guide(3, 2)
    z = mesh.nodes[mesh.tets][:, :, 2].mean(axis=1)
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=((z > 0.01) & (z < 0.03)).astype(int),
                  region_names=["vacuum", "slab"], tagged_faces=mesh.tagged_faces)
    return mesh, {**kwargs, "relative_permittivity": {"vacuum": 1.0, "slab": 4.0 + 0.5j}}


CASES = {"layer order 1": lambda: _ended_guide(4, 1), "layer order 2": lambda: _ended_guide(3, 2),
         "open cube, layer on five sides": _open_cube, "lossy slab, layer order 2": _slab_guide,
         "uneven guide, layer order 2": _uneven_guide}


@pytest.mark.parametrize("name", list(CASES))
def test_h1_agreement_with_the_direct_solve(name, record_property):
    mesh, kwargs = CASES[name]()
    port = kwargs["port_faces"][0]
    direct = solve_time_harmonic_electric_field_3d(mesh, driven_port=port, **kwargs)
    iterate = solve_time_harmonic_electric_field_3d(mesh, driven_port=port, solver="gmres", **kwargs)
    last = dict(sweeping.LAST)
    d, i = direct.electric_field_line_integral, iterate.electric_field_line_integral
    field = float(np.linalg.norm(i - d)/np.linalg.norm(d))
    s = float(np.max(np.abs(iterate.scattering_parameter - direct.scattering_parameter)))
    record_property(name, {"field": field, "s": s, **last})
    assert last["slabs"] >= 2 and last["residual"] <= 1e-10 and last["error"] <= 1e-7
    assert field <= 1e-8 and s <= 1e-8, (field, s)


def _order_two_solve(mesh, solver, frequency, port_faces, absorbing_faces=None, tolerance=1e-10):
    """Free unknowns' solution for the first port at order 2 without a layer, which the public functions refuse."""
    data = maxwell3d._validate(mesh, frequency, 1.0, port_faces, absorbing_faces)
    k0, eps, ports, absorbing, geometry, betas = data
    space, modes, free, factor = maxwell3d._setup_p2(mesh, k0, eps, ports, absorbing, geometry, betas, None, solver,
                                                    tolerance)
    return maxwell3d._solve_port(space.num_dofs, geometry, betas, modes, free, factor, 0)


def test_order_two_without_a_layer_is_refused_but_solved_right():
    mesh = _with_port(box_mesh(0.03, 0.03, 0.03, 6, 6, 6), 0.015)
    problem = dict(frequency=1.5*FC, port_faces=["port"], absorbing_faces=OPEN)
    with pytest.raises(ValueError, match="only with a pml"):
        scattering_matrix_3d(mesh, relative_permittivity=1.0, element_order=2, solver="gmres", **problem)
    (direct, s_direct), (iterate, s_iterate) = (_order_two_solve(mesh, solver, **problem)
                                                for solver in ("direct", "gmres"))
    assert np.linalg.norm(iterate - direct) <= 1e-8*np.linalg.norm(direct) and abs(s_iterate - s_direct).max() <= 1e-8


def test_slabs_are_four_elements_thick_also_on_a_graded_mesh():
    mesh = tm.guide(4)
    cell = np.floor(mesh.nodes[mesh.tets].mean(axis=1)[:, 2]/(tm.L/16)).astype(int)
    assert np.array_equal(sweeping.slab_index(mesh), cell//4)
    size = 4.0**np.linspace(0, 1, 12)
    planes = np.concatenate([[0.0], np.cumsum(size/size.sum()*tm.L)])
    uniform = box_mesh(tm.A, tm.B, tm.L, 4, 2, 12)
    nodes = uniform.nodes.copy()
    nodes[:, 2] = planes[np.rint(nodes[:, 2]/tm.L*12).astype(int)]
    cell = np.floor(uniform.nodes[uniform.tets].mean(axis=1)[:, 2]/(tm.L/12)).astype(int)
    assert np.array_equal(sweeping.slab_index(Mesh3D(nodes, uniform.tets)), cell//4)


def _assembly(monkeypatch, mesh, kwargs):
    """The global system and the object that assembles the slabs' local ones."""
    kept = {}

    def keep(system, free, mesh, space, k0, eps, surfaces, layer, tolerance):
        kept.update(system=system.tocsr(), assembly=sweeping._Assembly(mesh, space, k0, eps, surfaces, layer))
        raise ValueError("kept")

    monkeypatch.setattr(sweeping, "SweepingFactor", keep)
    with pytest.raises(ValueError, match="kept"):
        scattering_matrix_3d(mesh, solver="gmres", **kwargs)
    return kept["system"], kept["assembly"]


def _impedance_part(monkeypatch, assembly, tets):
    """(dofs, matrix, its impedance term alone) of the tetrahedra ``tets``."""
    dofs, full = assembly.local(tets)
    with monkeypatch.context() as patch:
        patch.setattr(assembly, "_impedance", lambda space, faces, admittance: sp.csr_matrix(
            (space.num_edges if isinstance(space, EdgeSpace3D) else space.num_dofs,)*2))
        _, without = assembly.local(tets)
    return dofs, full, (full - without).tocsr()


@pytest.mark.parametrize("order", (1, 2))
def test_local_matrices_reproduce_the_global_system(monkeypatch, order):
    """On all tetrahedra the local assembly is the global system. On two halves of the mesh it is the global system plus
    the impedance term of the cut, once from each side."""
    mesh, kwargs = _ended_guide(3, order)
    system, assembly = _assembly(monkeypatch, mesh, kwargs)
    scale = abs(system).max()
    dofs, local = assembly.local(np.arange(len(mesh.tets)))
    assert abs(local - system[dofs][:, dofs]).max() <= 1e-13*scale
    upper = mesh.nodes[mesh.tets].mean(axis=1)[:, 2] > 0.75*(tp.L + tp.D)                  # the cut lies in the layer
    total = sp.csr_matrix(system.shape, dtype=complex)
    for part in (upper, ~upper):
        dofs, local, term = _impedance_part(monkeypatch, assembly, np.flatnonzero(part))
        assert abs(term).max() > 1e-6*scale
        spread = sp.csr_matrix((np.ones(len(dofs)), (dofs, np.arange(len(dofs)))), shape=(system.shape[0], len(dofs)))
        total = total + spread @ (local - term) @ spread.T
    assert abs(total - system).max() <= 1e-13*scale


@pytest.mark.parametrize("order", (1, 2))
def test_impedance_term_is_the_absorbing_condition(monkeypatch, order):
    """Outside a layer the term is -i k0 times the tangential mass of the cut, as on an absorbing face."""
    mesh, kwargs = _ended_guide(3, order)
    _, assembly = _assembly(monkeypatch, mesh, kwargs)
    z = 0.5*tp.L
    lower = np.flatnonzero(mesh.nodes[mesh.tets].mean(axis=1)[:, 2] < z)
    dofs, _, term = _impedance_part(monkeypatch, assembly, lower)
    cut = _cut_faces(mesh, lower, z)
    space = assembly.space
    expected = -1j*assembly.k0*(wall_mass(space, cut) if order == 1 else space.face_mass(cut)).tocsr()
    assert abs(term - expected[dofs][:, dofs]).max() <= 1e-12*abs(expected).max()


def _cut_faces(mesh, tets, z):
    faces = np.sort(mesh.tets[tets][:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]], axis=2).reshape(-1, 3)
    return faces[np.all(abs(mesh.nodes[faces][:, :, 2] - z) < 1e-9, axis=1)]


def test_impedance_term_inside_the_layer(monkeypatch):
    """A cut at constant z of the open cube runs through the layers on x0, x1, y0 and y1. In the stretched medium the
    field x has the tangential part 1/s_x and the area is s_x s_y dA, so the term is -i k0 sum of (s_y/s_x) dA for it, and
    s_x/s_y for the field y; s_j = 1 + i sigma/omega (depth/thickness)^2, written out here, at the face centroids."""
    inner, thickness = 0.02, 0.01
    mesh, kwargs = _open_cube(inner, thickness)
    _, assembly = _assembly(monkeypatch, mesh, kwargs)
    lower = np.flatnonzero(mesh.nodes[mesh.tets].mean(axis=1)[:, 2] < inner/2)
    dofs, _, term = _impedance_part(monkeypatch, assembly, lower)
    corners = mesh.nodes[_cut_faces(mesh, lower, inner/2)]
    area = 0.5*np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1)
    depth = np.maximum(np.maximum(thickness - corners.mean(axis=1), corners.mean(axis=1) - thickness - inner), 0.0)
    rate = kwargs["pml"].pml_absorption_rate["x0"]/(2*np.pi*kwargs["frequency"])
    stretch = 1.0 + 1j*rate*(depth/thickness)**2
    for axis, weight in ((0, stretch[:, 1]/stretch[:, 0]), (1, stretch[:, 0]/stretch[:, 1])):
        edges = assembly.space.edges[dofs]
        field = mesh.nodes[edges[:, 1], axis] - mesh.nodes[edges[:, 0], axis]
        expected = -1j*assembly.k0*np.sum(area*weight)
        assert abs(expected.real) > 0.1*abs(expected.imag)                               # the layer does enter
        assert abs(field @ (term @ field) - expected) <= 1e-12*abs(expected)


def test_open_cube_needs_few_iterations():
    """A defect of the interface condition leaves the field right and shows only here."""
    mesh, kwargs = _open_cube()
    scattering_matrix_3d(mesh, solver="gmres", **kwargs)
    assert sweeping.LAST["iterations"] <= ITERATION_CAP


def test_a_wrong_slab_solve_still_gives_the_right_field(monkeypatch):
    mesh, kwargs = _ended_guide(3, 1)
    direct = scattering_matrix_3d(mesh, **kwargs).scattering_parameter
    build = sweeping._Sweep.__init__

    def damaged(self, *arguments):
        build(self, *arguments)
        self.slabs[0][2] = self.slabs[0][2]*1e-3

    monkeypatch.setattr(sweeping._Sweep, "__init__", damaged)
    assert np.max(np.abs(scattering_matrix_3d(mesh, solver="gmres", **kwargs).scattering_parameter - direct)) <= 1e-8


def test_refusals_name_the_reason_and_a_next_step(monkeypatch):
    mesh, kwargs = _ended_guide(3, 1)
    with pytest.raises(ValueError, match="level of rounding; use a relative_tolerance of 1e-12 or more"):
        scattering_matrix_3d(mesh, solver="gmres", relative_tolerance=1e-17, **kwargs)
    monkeypatch.setattr(sweeping, "MAX_ITERATIONS", 2)
    with pytest.raises(ValueError, match='GMRES stopped after 2 iterations .* use solver="direct", or a coarser mesh'):
        scattering_matrix_3d(mesh, solver="gmres", **kwargs)


def _closed_box_in_the_guide():
    """The ended guide and, not connected to it, a closed box; the box's lowest discrete resonance (Hz)."""
    guide, box = tp.mesh(3), box_mesh(0.018, 0.009, 0.018, 4, 2, 4)
    space = EdgeSpace3D(box)
    free = np.setdiff1d(np.arange(space.num_edges), space.boundary_edge_ids())
    stiffness, mass = (matrix(space)[free][:, free].tocsc() for matrix in (assemble_curlcurl_3d, assemble_edge_mass_3d))
    near = (2*np.pi*11.8e9/tm.C0)**2
    square = sla.eigsh(stiffness, k=1, M=mass, sigma=near, which="LM", v0=np.ones(len(free)))[0][0]
    faces = np.vstack(list(box.tagged_faces.values())) + guide.num_nodes
    mesh = Mesh3D(np.vstack([guide.nodes, box.nodes + [0.001, 0.0005, 0.011]]),
                  np.vstack([guide.tets, box.tets + guide.num_nodes]), tagged_faces={**guide.tagged_faces, "box": faces})
    return mesh, np.sqrt(square)*tm.C0/(2*np.pi)


def test_h2_a_resonance_is_refused_with_a_next_step():
    """The drive does not reach the box, so the residual converges at its resonance; only the estimate sees it."""
    mesh, resonance = _closed_box_in_the_guide()
    kwargs = dict(relative_permittivity=1.0, port_faces=["z0"], pml=tp.layer(1e-3))
    with pytest.raises(ValueError, match="singular Maxwell system"):
        scattering_matrix_3d(mesh, frequency=resonance, **kwargs)
    with pytest.raises(ValueError, match='resonance of the structure.*shift the frequency.*use solver="direct"'):
        scattering_matrix_3d(mesh, frequency=resonance, solver="gmres", **kwargs)
    assert sweeping.LAST["residual"] <= 1e-10
    off = [scattering_matrix_3d(mesh, frequency=1.01*resonance, solver=solver, **kwargs).scattering_parameter
           for solver in ("direct", "gmres")]
    assert np.max(np.abs(off[1] - off[0])) <= 1e-8


def _blocked_guide():
    """The guide, m = 3, shorted at z1, with a conducting block over cells 5 and 6 of 12 along z that leaves an opening
    of 2 x 1 cells: a cavity behind an iris."""
    guide = tm.guide(3)
    i, j, k = (guide.nodes[guide.tets].mean(axis=1)/(tm.A/6)).astype(int).T
    block = (k >= 5) & (k < 7) & ~((i >= 2) & (i < 4) & (j == 1))
    used, tets = np.unique(guide.tets[~block], return_inverse=True)
    mesh = Mesh3D(guide.nodes[used], tets.reshape(-1, 4))
    faces, owner = sweeping._exterior(mesh.tets)
    corners = mesh.nodes[faces]
    normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    inward = np.einsum("fd,fd->f", normal, mesh.nodes[mesh.tets[owner]].mean(axis=1) - corners[:, 0]) > 0
    faces[inward] = faces[inward][:, [0, 2, 1]]
    port = np.all(corners[:, :, 2] < 1e-12, axis=1)
    return Mesh3D(mesh.nodes, mesh.tets, tagged_faces={"z0": faces[port], "wall": faces[~port]})


@pytest.mark.parametrize("distance", (1e-2, 1e-4))
def test_h2_never_a_wrong_field_near_a_resonance(distance, record_property):
    """1.54660782541316 fc is this mesh's discrete resonance at order 2 (secant iteration on the Rayleigh quotient);
    the residual understates the error there by up to 1e3."""
    mesh = _blocked_guide()
    problem = dict(frequency=(1.0 + distance)*1.54660782541316*FC, port_faces=["z0"])
    direct, _ = _order_two_solve(mesh, "direct", **problem)
    try:
        iterate, _ = _order_two_solve(mesh, "gmres", **problem)
    except ValueError as refusal:
        assert distance < 1e-2 and "resonance" in str(refusal)
        return
    error = float(np.linalg.norm(iterate - direct)/np.linalg.norm(direct))
    record_property("error", error)
    assert error <= 1e-6


@pytest.mark.parametrize("distance", (1e-3, 1e-4))
def test_a_loose_tolerance_returns_no_field_that_is_far_off(distance):
    """Beside the cavity's resonance the residual says little; the accepted estimate stays at 1 % however loose the
    tolerance is."""
    mesh = _blocked_guide()
    problem = dict(frequency=(1.0 + distance)*1.54660782541316*FC, port_faces=["z0"])
    direct, _ = _order_two_solve(mesh, "direct", **problem)
    for tolerance in (1e-1, 1e-2, 1e-3):
        try:
            iterate, _ = _order_two_solve(mesh, "gmres", tolerance=tolerance, **problem)
        except ValueError as refusal:
            assert "resonance" in str(refusal)
            continue
        assert np.linalg.norm(iterate - direct) <= 1e-2*np.linalg.norm(direct)


def test_the_order_one_path_without_a_layer_is_not_the_sweep(monkeypatch):
    pytest.importorskip("pyamg")

    def never(*arguments):
        raise AssertionError("the sweeping preconditioner was built")

    monkeypatch.setattr(maxwell3d, "_sweeping", never)
    kwargs = dict(frequency=1.5*FC, relative_permittivity=1.0, port_faces=["z0", "z1"])
    scattering_matrix_3d(tm.guide(3), solver="gmres", **kwargs)
    scattering_matrix_3d(tm.guide(3), element_order=2, **kwargs)
