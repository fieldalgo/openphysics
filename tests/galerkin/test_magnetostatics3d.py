# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D magnetostatics on Nedelec tetrahedra: gauge, sources, inductances and analytical cases.

The convergence series behind the accuracy bounds below are in
studies/magnetostatics3d_convergence.py and docs/packages/galerkin/magnetostatics_3d.md; the
tests run the coarse end of each series so they stay quick, with bounds taken from that record.
"""
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.constants import mu_0

from galerkin.core.spaces import EdgeSpace3D
from galerkin.edge3d import assemble_curlcurl_3d
from galerkin.magnetostatics3d import (
    COMPATIBILITY_LIMIT, _gauge, compatibility_residual, conduction_current_density,
    curl_current_density, inductance_matrix_3d, region_permeability, solve_magnetostatics_3d)
from galerkin.mesh3d import Mesh3D, box_mesh
from magnetostatics3d_cases import (
    BOX_WALLS, coax_bracket, coax_mesh, faces_between, gmsh_command, ring_cut_faces, rings_mesh,
    sphere_box_mesh, sphere_fields, toroid_field, toroid_inductance, toroid_mesh,
    torus_mutual_inductance, torus_self_inductance)

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")


# ----------------------------------------------------------------------------- gauge

@pytest.mark.parametrize("walls", [BOX_WALLS, [], ["z0", "z1"], ["x0"]])
def test_tree_spans_the_gradient_kernel(walls):
    """Tree edges = free vertices + wall components - 1, and K annihilates every kernel gradient."""
    mesh = box_mesh(1.0, 0.8, 0.6, 3, 3, 2)
    space = EdgeSpace3D(mesh)
    faces = np.concatenate([mesh.tagged_faces[w] for w in walls]) if walls else np.zeros((0, 3), int)
    g = _gauge(space, faces)
    components = {(): 0, ("x0",): 1, ("z0", "z1"): 2}.get(tuple(walls), 1)
    wall_nodes = np.unique(faces)
    assert g.wall_components == components
    assert len(g.tree_edges) == g.kernel_dimension == mesh.num_nodes - len(wall_nodes) + components - 1
    assert len(g.tree_edges) + len(g.cotree_edges) + len(g.wall_edges) == space.num_edges
    K = assemble_curlcurl_3d(space).tocsr()
    grad = np.zeros((space.num_edges, g.num_vertices))
    grad[g.free_edges] = g.incidence.toarray()
    assert np.abs(K @ grad).max() <= 1e-12 * abs(K).max()
    # the cotree block is nonsingular: its smallest eigenvalue is well away from zero
    Kcc = K[g.cotree_edges][:, g.cotree_edges].toarray()
    ev = np.linalg.eigvalsh(Kcc)
    assert ev.min() > 1e-6 * ev.max()


def test_two_trees_give_the_same_flux_density():
    mesh = toroid_mesh(8)
    J = curl_current_density(mesh, toroid_field)
    bfs = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, tree="bfs")
    dfs = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, tree="dfs")
    assert not np.array_equal(bfs.gauge.tree_edges, dfs.gauge.tree_edges)
    scale = np.abs(bfs.magnetic_flux_density).max()
    assert np.abs(bfs.magnetic_flux_density - dfs.magnetic_flux_density).max() <= 1e-10 * scale
    assert abs(bfs.magnetic_energy / dfs.magnetic_energy - 1) <= 1e-10


# ----------------------------------------------------------------------------- T1 toroid

def test_toroid_inductance_energy_and_linkage():
    """T1: exact reference, no box error; n = 14 is the coarse end of the study series."""
    mesh = toroid_mesh(14)
    res = solve_magnetostatics_3d(mesh, current_density=curl_current_density(mesh, toroid_field),
                                  flux_walls=BOX_WALLS)
    linkage = res.source_work
    energy = 2 * res.magnetic_energy
    assert abs(energy / linkage - 1) <= 1e-10
    assert res.compatibility <= 1e-12
    ref = toroid_inductance()
    assert abs(linkage / ref - 1) <= 0.09          # study: -8.18e-2 at n = 14
    # outside the toroid's shell the exact field is zero; the discrete one is small there
    cen = mesh.nodes[mesh.tets].mean(axis=1)
    r = np.hypot(cen[:, 0], cen[:, 1])
    far = (r > 0.68) | (cen[:, 2] < -0.15) | (cen[:, 2] > 0.75)
    inside = (r > 0.25) & (r < 0.45) & (cen[:, 2] > 0.05) & (cen[:, 2] < 0.55)
    b = np.linalg.norm(res.magnetic_flux_density, axis=1)
    assert b[far].max() < 0.2 * b[inside].mean()


def test_curl_source_current_through_a_disk_is_the_circulation():
    """J = curl(Pi T): its flux through the mesh faces of z = 0.3 inside |x|, |y| < 0.3 (rim in the
    gap a < r < b, where psi = I) is the circulation of Pi T around the rim, i.e. the current."""
    mesh = toroid_mesh(14)                          # z planes every 0.1 from -0.2
    J = curl_current_density(mesh, toroid_field)
    p = mesh.nodes
    loc = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    faces = np.concatenate([mesh.tets[:, list(q)] for q in loc])
    owner = np.tile(np.arange(mesh.num_tets), 4)
    q = p[faces]
    on = ((np.abs(q[:, :, 2] - 0.3).max(axis=1) < 1e-12)
          & (np.abs(q[:, :, 0]).max(axis=1) <= 0.3 + 1e-12) & (np.abs(q[:, :, 1]).max(axis=1) <= 0.3 + 1e-12))
    faces, owner = faces[on], owner[on]
    n = np.cross(p[faces[:, 1]] - p[faces[:, 0]], p[faces[:, 2]] - p[faces[:, 0]]) / 2
    n *= np.sign(n[:, 2])[:, None]
    flux = np.einsum("fd,fd->f", J[owner], n)
    # every face appears once per owning tet; J . n is the same from both sides (normal continuity)
    _, first, counts = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    assert np.all(counts == 2)
    assert np.abs(flux.sum() / 2 - flux[first].sum()) <= 1e-12
    assert flux[first].sum() == pytest.approx(1.0, rel=1e-10)
    assert len(first) == 72                         # 6 x 6 squares of two triangles


# ----------------------------------------------------------------------------- refusals

def test_refusals():
    mesh = toroid_mesh(4)
    J = curl_current_density(mesh, toroid_field)
    rng = np.random.default_rng(0)
    with pytest.raises(ValueError, match="not discretely divergence free"):
        solve_magnetostatics_3d(mesh, current_density=rng.normal(size=(mesh.num_tets, 3)),
                                flux_walls=BOX_WALLS)
    with pytest.raises(ValueError, match="finite and positive"):
        solve_magnetostatics_3d(mesh, current_density=J, relative_permeability=0.0, flux_walls=BOX_WALLS)
    with pytest.raises(ValueError, match="finite and positive"):
        solve_magnetostatics_3d(mesh, current_density=J, relative_permeability=np.nan, flux_walls=BOX_WALLS)
    with pytest.raises(TypeError, match="not a str"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls="x0")
    with pytest.raises(ValueError, match="names no tagged faces"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=["nope"])
    with pytest.raises(ValueError, match=r"\(T, 3\)"):
        solve_magnetostatics_3d(mesh, current_density=J[:-1], flux_walls=BOX_WALLS)
    with pytest.raises(ValueError, match="tree"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, tree="random")
    with pytest.raises(ValueError, match="finite real"):
        solve_magnetostatics_3d(mesh, current_density=J.astype(complex), flux_walls=BOX_WALLS)
    with pytest.raises(TypeError, match="region_permeability"):
        solve_magnetostatics_3d(mesh, current_density=J, relative_permeability={"a": 2.0}, flux_walls=BOX_WALLS)
    tagged = Mesh3D(mesh.nodes, mesh.tets, regions=np.zeros(mesh.num_tets, int), region_names=["c"],
                    tagged_faces=mesh.tagged_faces)
    with pytest.raises(ValueError, match="exactly one"):
        conduction_current_density(tagged, "c", current=1.0)
    with pytest.raises(ValueError, match="exactly one"):
        conduction_current_density(tagged, "c", current=1.0, terminals=(tagged.tagged_faces["x0"],
                                   tagged.tagged_faces["x1"]), cut_faces=tagged.tagged_faces["y0"])
    with pytest.raises(ValueError, match="empty"):
        conduction_current_density(tagged, "c", current=1.0, cut_faces=np.zeros((0, 3), int))
    with pytest.raises(ValueError, match="unknown regions"):
        conduction_current_density(tagged, "d", current=1.0, terminals=(tagged.tagged_faces["x0"],
                                   tagged.tagged_faces["x1"]))
    with pytest.raises(ValueError, match="one finite non-zero current"):
        inductance_matrix_3d(mesh, current_densities=[J], currents=[0.0], flux_walls=BOX_WALLS)


def test_straight_bar_between_walls_and_its_natural_side():
    """A bar conductor from x0 to x1 inside a box: terminals on flux walls are compatible; the
    same current with x1 left natural leaves through a natural face and is refused."""
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    cen = mesh.nodes[mesh.tets].mean(axis=1)
    bar = (np.abs(cen[:, 1] - 0.5) < 0.25) & (np.abs(cen[:, 2] - 0.5) < 0.25)
    m = Mesh3D(mesh.nodes, mesh.tets, regions=bar.astype(int), region_names=["air", "bar"],
               tagged_faces=mesh.tagged_faces)

    def in_bar(name):
        f = m.tagged_faces[name]
        q = m.nodes[f].mean(axis=1)
        return f[(np.abs(q[:, 1] - 0.5) < 0.25) & (np.abs(q[:, 2] - 0.5) < 0.25)]

    J, info = conduction_current_density(m, "bar", current=2.0, terminals=(in_bar("x0"), in_bar("x1")))
    # uniform DC: J = I / area along +x (the bar cross-section is 0.5 x 0.5)
    assert np.allclose(J[bar], [8.0, 0.0, 0.0], rtol=0, atol=1e-12)
    assert info["conductance_ratio"] == pytest.approx(0.25, rel=1e-12)
    link, energy, res = inductance_matrix_3d(m, current_densities=[J], currents=[2.0], flux_walls=BOX_WALLS)
    assert abs(energy[0, 0] / link[0, 0] - 1) <= 1e-10 and link[0, 0] > 0
    with pytest.raises(ValueError, match="not discretely divergence free"):
        solve_magnetostatics_3d(m, current_density=J, flux_walls=["x0", "y0", "y1", "z0", "z1"])


# ----------------------------------------------------------------------------- T2/T3 coax

def _two_d_coax(mesh, a, b, current):
    """2D P1 A_z (-div nu grad A_z = J_z, natural outer boundary) on the z0 cross-section."""
    import scipy.sparse.linalg as spla
    f = mesh.tagged_faces["z0"]
    nodes = np.unique(f)
    loc = np.full(mesh.num_nodes, -1)
    loc[nodes] = np.arange(len(nodes))
    t = loc[f]
    P = mesh.nodes[nodes][:, :2][t]
    d1, d2 = P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    area = 0.5 * np.abs(det)
    G = np.zeros((len(t), 3, 2))
    for i in range(3):
        e = P[:, (i + 2) % 3] - P[:, (i + 1) % 3]
        G[:, i, 0], G[:, i, 1] = -e[:, 1], e[:, 0]
    G /= det[:, None, None]
    Ke = np.einsum("tad,tbd->tab", G, G) * area[:, None, None] / mu_0
    K = sp.coo_array((Ke.ravel(), (np.repeat(t, 3, 1).ravel(), np.tile(t, (1, 3)).ravel())),
                     shape=(len(nodes),) * 2).tocsr()
    r = np.hypot(*P.mean(axis=1).T)
    inner, outer = r < a, r > b
    Jz = np.where(inner, current / area[inner].sum(), np.where(outer, -current / area[outer].sum(), 0.0))
    load = np.bincount(t.ravel(), weights=np.repeat(Jz * area / 3, 3), minlength=len(nodes))
    A = np.zeros(len(nodes))
    A[1:] = spla.spsolve(K[1:, 1:].tocsc(), load[1:])
    return load @ A / current ** 2


@needs_gmsh
def test_coax_per_unit_length_and_its_2d_twin():
    """T2/T3 at lc = 0.05 (the study's second point): 3D L' within 1e-2 of the exact value, the 2D
    P1 twin on the same cross-section closer to the 3D value than either is to the reference."""
    a, b, c, length, current = 0.1, 0.3, 0.4, 0.1, 1.0
    mesh = coax_mesh(a, b, c, length, 0.05, 2)
    Ji, _ = conduction_current_density(mesh, "inner", current=current,
                                       terminals=(faces_between(mesh, "z0", 0, a),
                                                  faces_between(mesh, "z1", 0, a)))
    Jo, _ = conduction_current_density(mesh, "outer", current=current,
                                       terminals=(faces_between(mesh, "z1", b, c),
                                                  faces_between(mesh, "z0", b, c)))
    link, energy, res = inductance_matrix_3d(mesh, current_densities=[Ji + Jo], currents=[current],
                                             flux_walls=["z0", "z1"])
    assert res.gauge.wall_components == 2
    assert res.compatibility <= 1e-12
    assert abs(energy[0, 0] / link[0, 0] - 1) <= 1e-10
    ref = mu_0 / (2 * np.pi) * coax_bracket(a, b, c)
    per_length = link[0, 0] / length
    assert abs(per_length / ref - 1) <= 1e-2           # study: -6.30e-3 at lc = 0.05
    two_d = _two_d_coax(mesh, a, b, current)
    assert abs(per_length / two_d - 1) <= max(abs(per_length / ref - 1), abs(two_d / ref - 1))
    # the inner conductor alone puts a net current between the two disconnected walls
    with pytest.raises(ValueError, match="disconnected flux walls"):
        solve_magnetostatics_3d(mesh, current_density=Ji, flux_walls=["z0", "z1"])


# ----------------------------------------------------------------------------- T4 sphere

@needs_gmsh
def test_permeable_sphere_in_a_uniform_field():
    """T4 at clmax = 0.1 (study's second point): mean B_z inside within 3e-2 of 3 mu_r/(mu_r+2)."""
    radius, half, mur = 0.3, 0.6, 4.0
    mesh = sphere_box_mesh(radius, half, 0.1)
    b_in, a_out, _ = sphere_fields(radius, mur)
    res = solve_magnetostatics_3d(mesh, current_density=np.zeros((mesh.num_tets, 3)),
                                  relative_permeability=region_permeability(mesh, {"sphere": mur}),
                                  flux_walls=["box"], wall_vector_potential=a_out)
    from galerkin.core.tets import tet_gradients
    _, vol = tet_gradients(mesh)
    inside = mesh.regions == 0
    mean = np.sum(vol[inside] * res.magnetic_flux_density[inside, 2]) / vol[inside].sum()
    assert abs(mean / b_in - 1) <= 3e-2                 # study: -2.10e-2 at clmax = 0.1
    assert np.abs(res.magnetic_flux_density[inside, :2]).max() < 0.1 * b_in


# ----------------------------------------------------------------------------- T5 rings

@needs_gmsh
def test_two_rings_cut_sources_matrix_properties():
    """T5 coarse: cut-driven DC currents, symmetric positive definite 2x2 matrix, energy = linkage,
    current through the cut = I; values within the study's box-1.5 errors of the Neumann reference."""
    major, minor, dz, current = 0.5, 0.05, 0.2, 1.0
    mesh = rings_mesh(major, minor, 1.5, 0.04, 0.3, dz)
    J, cuts = [], []
    for name in ("ring1", "ring2"):
        cut = ring_cut_faces(mesh, name)
        j, info = conduction_current_density(mesh, name, current=current, cut_faces=cut)
        J.append(j)
        cuts.append(cut)
        assert info["current"] == current
    # The variationally consistent current through the cut: with tau the cut function (1 at the cut
    # nodes on one side, linear in each tetrahedron touching them on that side, 0 elsewhere),
    # I = -int J . grad tau over the + side, and +int J . grad tau' over the - side. Sides are
    # classified here from coordinates (y > 0 or y < 0 near x > 0), not by the module's own split.
    from galerkin.core.tets import tet_gradients
    g, vol = tet_gradients(mesh)
    ring = mesh.regions == 1
    cut_nodes = np.unique(cuts[0])
    cen = mesh.nodes[mesh.tets].mean(axis=1)
    star = ring & np.isin(mesh.tets, cut_nodes).any(axis=1) & (cen[:, 0] > 0)
    for side, sign in ((cen[:, 1] > 0, -1.0), (cen[:, 1] < 0, 1.0)):
        sel = star & side
        tau = np.isin(mesh.tets[sel], cut_nodes).astype(float)
        grad_tau = np.einsum("ta,tad->td", tau, g[sel])
        consistent = sign * np.sum(vol[sel] * np.einsum("td,td->t", J[0][sel], grad_tau))
        assert consistent == pytest.approx(current, rel=1e-10)
    # the one-sided face flux is only first-order consistent (P1 J has normal jumps)
    p = mesh.nodes
    loc = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    faces = np.sort(np.concatenate([mesh.tets[:, list(q)] for q in loc]), axis=1)
    owner = np.tile(np.arange(mesh.num_tets), 4)
    key = {tuple(f): o for f, o in zip(faces, owner)}
    c = cuts[0]
    area = np.cross(p[c[:, 1]] - p[c[:, 0]], p[c[:, 2]] - p[c[:, 0]]) / 2
    through = sum(J[0][key[tuple(sorted(f))]] @ n for f, n in zip(c, area))
    assert through == pytest.approx(current, rel=0.05)
    link, energy, res = inductance_matrix_3d(mesh, current_densities=J, currents=[current, current],
                                             flux_walls=["box"])
    assert np.abs(link - link.T).max() <= 1e-10 * np.abs(link).max()
    assert np.abs(energy - link).max() <= 1e-10 * np.abs(link).max()
    assert np.linalg.eigvalsh(0.5 * (link + link.T)).min() > 0
    assert res.compatibility <= COMPATIBILITY_LIMIT
    L_ref = torus_self_inductance(major, minor, 12, 24, 12, 48)
    M_ref = torus_mutual_inductance(major, minor, dz, 12)
    assert -0.08 <= link[0, 0] / L_ref - 1 <= 0       # flux walls lower L; study series in the docs
    assert -0.10 <= link[0, 1] / M_ref - 1 <= 0


def test_neumann_reference_against_the_thin_wire_limit():
    """The torus reference approaches mu0 R (ln(8R/a) - 7/4) (uniform current, a << R) and
    converges under refinement of its own quadrature."""
    coarse = torus_self_inductance(0.5, 0.05, 12, 24, 12, 48)
    fine = torus_self_inductance(0.5, 0.05, 24, 48, 24, 96)
    assert abs(coarse / fine - 1) <= 1e-5
    thin = mu_0 * 0.5 * (np.log(8 * 0.5 / 0.05) - 1.75)
    assert abs(fine / thin - 1) <= 3e-3
    assert torus_mutual_inductance(0.5, 0.05, 0.2, 12) == pytest.approx(
        torus_mutual_inductance(0.5, 0.05, 0.2, 16), rel=1e-10)


def test_compatibility_residual_scale():
    mesh = toroid_mesh(6)
    space = EdgeSpace3D(mesh)
    g = _gauge(space, np.concatenate([mesh.tagged_faces[w] for w in BOX_WALLS]))
    assert compatibility_residual(g, np.zeros(space.num_edges)) == 0.0
