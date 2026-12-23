# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.electrostatics3d against exact P1 identities and refsol's closed forms.

Pre-registered 2026-12-04, before any code or measurement:

- EC1: on the two-shell mesh at h = 0.1 the charge route Q_ij (reaction sums) and the energy route
  V_i^T K V_j (K assembled independently by assemble_stiffness_3d) agree to 1e-10 of max|Q|, and Q is
  symmetric to 1e-10, both read before symmetrising; a stiffness 1% off, or reactions of the held nodes
  0.1% off, make capacitance_matrix_3d raise (its energy route reads the element fields only).
- EC2: a 1 x 1 x 0.3 m box, 4 x 4 x 6 cells, layers eps 2 below the grid plane z = 0.1 and 5 above,
  z = 0 at 1 V and z = 0.3 grounded: C within 1e-12 of refsol.layered_plate_capacitance, the stored
  energy C V^2 / 2 to 1e-12 and every nodal potential within 1e-12 V of the piecewise-linear exact one.
- EC4(a): meshloom's nested spheres (0.5, 0.75, 1.0) at h = 0.1, eps 2 and 5, conductors the inner and
  the middle sphere, the outer one grounded: C12 = -C11 to 1e-10 of max|C| (the two excitations sum
  to 1 in the inner gap), and C22 - C11 equals a separate solve on the outer gap's tetrahedra to 1e-10.
- EC7: the EC2 box (eps 2) with rho = 1e-9 C/m^3 and both plates grounded: the applied charge sums to
  rho times the volume to 1e-12, reaction plus applied charge cancel to 1e-10 of |free_charge|, and the
  free-node residual is at most 1e-10 of the largest applied charge. The nodal error against the 1D
  parabola is printed only.
- EC8: refusals, as in 2D.
- EC9: EC2 with eps 2(1 + 0.01i) and 5(1 + 0.02i) within 1e-12 of refsol with Im C > 0; EC4's matrix
  with complex eps has a positive semidefinite Im C (eigenvalues >= -1e-12 of the largest).
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0

from galerkin import Mesh3D, box_mesh, from_mesher
from galerkin import electrostatics3d as es3
from galerkin.assembly3d import assemble_stiffness_3d
from galerkin.electrostatics3d import capacitance_matrix_3d, solve_electrostatics_3d
from refsol import electrostatics as ref

H1, H2, EPS1, EPS2 = 0.1, 0.2, 2.0, 5.0
SHELL_RADII, SHELL_EPS = (0.5, 0.75, 1.0), {"inner": 2.0, "outer": 5.0}


def plate(eps_low=EPS1, eps_high=EPS2):
    """The EC2 box: (mesh, bottom nodes, top nodes, per-tetrahedron eps)."""
    mesh = box_mesh(1.0, 1.0, H1 + H2, 4, 4, 6)
    z = mesh.nodes[:, 2]
    bottom, top = np.flatnonzero(np.isclose(z, 0.0)), np.flatnonzero(np.isclose(z, H1 + H2))
    centroid_z = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
    eps = np.where(centroid_z < H1, eps_low, eps_high)
    return mesh, bottom, top, eps


def shells(h=0.1, radii=SHELL_RADII):
    """meshloom's nested spheres: (mesh, {sphere tag: node ids}); regions "inner" and "outer"."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    from meshloom import builder
    names = (None, "gap") if len(radii) == 2 else (None, "inner", "outer")
    out = meshloom.generate3d(h=h, **builder.nested_spheres(h, radii=radii, names=names))
    nodes = {tag: np.unique(faces) for tag, faces in out["facet_faces_by_tag"].items()}
    return from_mesher(out), nodes


def shell_matrix(eps=SHELL_EPS, h=0.1):
    mesh, nodes = shells(h)
    conductors = {"inner": nodes["sphere0"], "middle": nodes["sphere1"]}
    return mesh, nodes, capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors=conductors,
                                              ground=nodes["sphere2"])


def test_ec1_charge_and_energy_routes_agree_before_symmetrising():
    mesh, nodes = shells()
    eps = mesh.by_region(np.array([SHELL_EPS[n] for n in mesh.region_names]))
    names = ("sphere0", "sphere1")
    results = [solve_electrostatics_3d(mesh, relative_permittivity=SHELL_EPS, ground=nodes["sphere2"],
                                       conductors={n: (nodes[n], 1.0 if n == excited else 0.0) for n in names})
               for excited in names]
    charge = np.array([[r.charge[n] for r in results] for n in names])
    K = assemble_stiffness_3d(mesh, epsilon_0 * eps)
    V = np.stack([r.electric_potential for r in results], axis=1)
    energy = V.T @ (K @ V)
    scale = np.max(np.abs(charge))
    print("EC1", np.max(np.abs(charge - energy)) / scale, np.max(np.abs(charge - charge.T)) / scale)
    assert np.max(np.abs(charge - energy)) <= 1e-10 * scale
    assert np.max(np.abs(charge - charge.T)) <= 1e-10 * scale


def refused_by_both_checks(monkeypatch, mesh, bottom, top, eps):
    """A single solve refuses by its own charge check, and without it the matrix refuses by the energy route."""
    with pytest.raises(ValueError, match="electrostatic solve failed the charge check: the charge of 'hot'"):
        solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors={"hot": (bottom, 1.0)}, ground=top)
    monkeypatch.setattr(es3.common, "check_charges", lambda *args: None)
    with pytest.raises(ValueError, match="energy and charge routes disagree"):
        capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"hot": bottom}, ground=top)


def test_ec1_a_doctored_stiffness_is_refused(monkeypatch):
    mesh, bottom, top, eps = plate()
    stiffness = es3._stiffness                       # the potentials stay right: only the reactions are 1% off
    monkeypatch.setattr(es3, "_stiffness", lambda *args: 1.01 * stiffness(*args))
    refused_by_both_checks(monkeypatch, mesh, bottom, top, eps)


@pytest.mark.parametrize("loss", [0.0, 0.02])
def test_ec1_a_flux_wrong_on_the_held_nodes_is_refused(loss, monkeypatch):
    """0.1% on every held node keeps the charge balance and the free residual; the element fields do not have it."""
    mesh, bottom, top, eps = plate()
    held, flux = np.concatenate([bottom, top]), es3._flux

    def wrong(K, differences):
        out = flux(K, differences)
        out[held] *= 1.001
        return out
    monkeypatch.setattr(es3, "_flux", wrong)
    refused_by_both_checks(monkeypatch, mesh, bottom, top, eps)


def test_ec1_a_charge_moved_between_grounded_conductors_is_refused(monkeypatch):
    """The energy does not change with the charges of conductors at the datum: each conductor is checked by itself."""
    mesh, bottom, top, eps = plate()
    left, right = np.array_split(top, 2)
    flux = es3._flux

    def wrong(K, differences):
        out = flux(K, differences)
        moved = 1e-3 * np.sum(out[left])
        out[left[0]] += moved
        out[right[0]] -= moved
        return out
    monkeypatch.setattr(es3, "_flux", wrong)
    with pytest.raises(ValueError, match="failed the charge check: the charge of 'left'"):
        solve_electrostatics_3d(mesh, relative_permittivity=eps, ground=bottom, free_charge_density=1e-9,
                                conductors={"left": (left, 0.0), "right": (right, 0.0)})


def test_ec1_a_free_charge_far_above_the_flux_is_solved():
    """Every node held, 1e-9 V across the gap and 1 C/m^3 in it: the reactions keep the rounding of the load."""
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 1)
    bottom, top = (np.unique(mesh.tagged_faces[name]) for name in ("z0", "z1"))
    result = solve_electrostatics_3d(mesh, relative_permittivity=1.0, conductors={"top": (top, 1e-9)}, ground=bottom,
                                     free_charge_density=1.0)
    assert result.charge["top"] == pytest.approx(-0.5, rel=1e-12, abs=0)


def _plate_exact(z, eps_low, eps_high):
    k = 1.0 / (H1 / eps_low + H2 / eps_high)
    return np.where(z <= H1, 1.0 - k * z / eps_low, 1.0 - k * (H1 / eps_low + (z - H1) / eps_high))


def test_ec2_layered_plate_is_exact():
    mesh, bottom, top, eps = plate()
    result = solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors={"hot": (bottom, 1.0)}, ground=top)
    c = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"hot": bottom}, ground=top)[0, 0]
    exact = ref.layered_plate_capacitance(thickness=(H1, H2), relative_permittivity=(EPS1, EPS2), length=(1.0, 1.0))
    potential = np.max(np.abs(result.electric_potential - _plate_exact(mesh.nodes[:, 2], EPS1, EPS2)))
    print("EC2", c / exact - 1, result.stored_energy / (0.5 * exact) - 1, potential)
    assert abs(c / exact - 1) <= 1e-12
    assert abs(result.charge["hot"] / exact - 1) <= 1e-12
    assert abs(result.stored_energy / (0.5 * exact) - 1) <= 1e-12
    assert potential <= 1e-12


def test_ec4a_two_shell_matrix_has_its_exact_structure():
    mesh, nodes, C = shell_matrix()
    scale = np.max(np.abs(C))
    # the outer gap alone: its tetrahedra, the middle sphere at 1 V and the outer one grounded
    outer = mesh.tets[mesh.regions == list(mesh.region_names).index("outer")]
    used = np.unique(outer)
    index = np.full(mesh.num_nodes, -1)
    index[used] = np.arange(len(used))
    gap = Mesh3D(mesh.nodes[used], index[outer])
    alone = capacitance_matrix_3d(gap, relative_permittivity=SHELL_EPS["outer"],
                                  conductors={"middle": index[nodes["sphere1"]]}, ground=index[nodes["sphere2"]])[0, 0]
    print("EC4a", abs(C[0, 1] + C[0, 0]) / scale, (C[1, 1] - C[0, 0]) / alone - 1)
    assert abs(C[0, 1] + C[0, 0]) <= 1e-10 * scale
    assert abs((C[1, 1] - C[0, 0]) / alone - 1) <= 1e-10


def test_ec7_free_charge_is_conserved():
    mesh, bottom, top, _ = plate()
    rho = 1e-9
    result = solve_electrostatics_3d(mesh, relative_permittivity=EPS1, conductors={},
                                     ground=np.concatenate([bottom, top]), free_charge_density=rho)
    volume = 1.0 * 1.0 * (H1 + H2)
    applied, reaction = result.applied_charge, result.reaction_charge
    free = np.setdiff1d(np.arange(mesh.num_nodes), np.concatenate([bottom, top]))
    z = mesh.nodes[:, 2]
    parabola = rho / (2 * epsilon_0 * EPS1) * z * (H1 + H2 - z)
    print("EC7", np.sum(applied) / (rho * volume) - 1, abs(np.sum(reaction) + np.sum(applied)) / abs(result.free_charge),
          np.max(np.abs(result.residual_charge[free])) / np.max(np.abs(applied)),
          "nodal error against the parabola (printed only):",
          np.max(np.abs(result.electric_potential - parabola)) / np.max(parabola))
    assert abs(np.sum(applied) / (rho * volume) - 1) <= 1e-12
    assert abs(result.free_charge / (rho * volume) - 1) <= 1e-12
    assert abs(np.sum(reaction) + np.sum(applied)) <= 1e-10 * abs(result.free_charge)
    assert np.max(np.abs(result.residual_charge[free])) <= 1e-10 * np.max(np.abs(applied))


def test_ec8_refusals():
    mesh, bottom, top, eps = plate()
    with pytest.raises(ValueError, match="shares mesh nodes"):
        solve_electrostatics_3d(mesh, relative_permittivity=1.0, conductors={"a": (bottom, 1.0)}, ground=bottom[:3])
    with pytest.raises(ValueError, match="'ground'"):
        solve_electrostatics_3d(mesh, relative_permittivity=1.0, conductors={"ground": (bottom, 1.0)}, ground=top)
    with pytest.raises(ValueError, match="reference_electric_potential"):
        solve_electrostatics_3d(mesh, relative_permittivity=1.0, conductors={})
    with pytest.raises(TypeError, match="relative_permittivity"):
        solve_electrostatics_3d(mesh, relative_permittivity="2", conductors={"a": (bottom, 1.0)}, ground=top)
    with pytest.raises(TypeError, match="free_charge_density"):
        solve_electrostatics_3d(mesh, relative_permittivity=1.0, conductors={"a": (bottom, 1.0)}, ground=top,
                                free_charge_density="1 C/m^3")
    with pytest.raises(ValueError, match="relative_permittivity"):
        solve_electrostatics_3d(mesh, relative_permittivity=np.tile(np.eye(3), (mesh.num_tets, 1, 1)),
                                conductors={"a": (bottom, 1.0)}, ground=top)
    with pytest.raises(ValueError, match="relative_permittivity"):
        solve_electrostatics_3d(mesh, relative_permittivity=2.0 - 0.1j, conductors={"a": (bottom, 1.0)}, ground=top)
    with pytest.raises(ValueError, match="needs ground"):
        capacitance_matrix_3d(mesh, relative_permittivity=1.0, conductors={"a": bottom})
    with pytest.raises(ValueError, match="outside the mesh"):
        solve_electrostatics_3d(mesh, relative_permittivity=1.0, conductors={"a": ([mesh.num_nodes], 1.0)}, ground=top)
    with pytest.raises(TypeError, match="Mesh3D"):
        solve_electrostatics_3d(box_mesh(1, 1, 1, 1, 1, 1).nodes, relative_permittivity=1.0, conductors={})


@pytest.mark.parametrize("library", ["jax", "torch"])
def test_ec8_live_arrays_are_refused(library):
    lib = pytest.importorskip(library)
    mesh, bottom, top, _ = plate()
    if library == "jax":
        value = lib.numpy.asarray(2.0)
    else:
        value = lib.tensor(2.0, dtype=lib.float64)
    with pytest.raises(TypeError, match="NumPy"):
        solve_electrostatics_3d(mesh, relative_permittivity=value, conductors={"a": (bottom, 1.0)}, ground=top)
    with pytest.raises(TypeError, match="NumPy"):
        solve_electrostatics_3d(mesh, relative_permittivity=2.0, conductors={"a": (bottom, value)}, ground=top)


def test_ec9_complex_permittivity():
    low, high = EPS1 * (1 + 0.01j), EPS2 * (1 + 0.02j)
    mesh, bottom, top, eps = plate(low, high)
    c = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"hot": bottom}, ground=top)[0, 0]
    exact = ref.layered_plate_capacitance(thickness=(H1, H2), relative_permittivity=(low, high), length=(1.0, 1.0))
    print("EC9 plate", abs(c / exact - 1), c.imag)
    assert abs(c / exact - 1) <= 1e-12
    assert c.imag > 0
    _, _, C = shell_matrix({"inner": 2.0 * (1 + 0.01j), "outer": 5.0 * (1 + 0.02j)})
    loss = np.linalg.eigvalsh(C.imag)
    print("EC9 shells, eigenvalues of Im C:", loss)
    assert np.all(loss >= -1e-12 * np.max(np.abs(loss)))
