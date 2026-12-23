# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi3d: the pieces of the steady 3D fluid–structure coupling on small meshes (default run).

Gates registered before the coupled solver was written (2026-12-23):
- (amendment 3) the transfer hands each fluid interface P2 force to the solid node at the same place (the T^T
  identity gate is withdrawn with the T^T transfer); P: a solid cube on rollers under a fluid at rest with a
  pressure on its top, every interface vertex's u_z within 1e-6 of the closed form at nu 0.3 and 0.49; C: a
  compliant layer under a channel, slab against solve_fsi_steady_2d on the same section, interface u_y at
  x = 0.5 m and its largest |u_y| within 2 %, the mean inflow pressure within 1 %; outflow (None, 0, 0) accepted;
  load_steps 1 and 3 reach the same state within 1e-6; a squeezed cell warns;
- the 3D mesh extension reproduces an affine motion within 1e-12 (uniform stiffness on any mesh; the 1/volume
  stiffness on a mesh of equal volumes, where it is the same operator);
- F1 on a coupled state: the loads handed to the solid sum to the fluid's interface force within 1e-13 per
  component relative to the total;
- the refusals of amendment 2, item 8, and the input checks.
The slab and duct gates (S, B, F, R) are in test_fsi3d_slab.py and test_fsi3d_plate.py (slow) and in runs of the
study outside the test suite.
"""
import warnings

import numpy as np
import pytest

import fsi3d_cases as c3
from galerkin import fsi3d
from galerkin import _navier_stokes3d_common as ns_common
from galerkin import _stokes3d_common as common
from galerkin.fsi import FsiConvergenceError
from galerkin.mesh3d import Mesh3D
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

RHO, MU = 1000.0, 1.0
SUPPORTS = {"wall": (0.0, 0.0, 0.0), "side": (None, None, 0.0)}


def _solve(mesh=None, **kw):
    base = dict(mass_density=RHO, dynamic_viscosity=MU, prescribed_velocity=c3.small_channel_conditions(0.05),
                youngs_modulus=2e3, poisson_ratio=0.3, prescribed_displacement=SUPPORTS)
    base.update(kw)
    return fsi3d.solve_fsi_steady_3d(c3.small_channel() if mesh is None else mesh, **base)


@pytest.fixture(scope="module")
def coupled():
    return _solve()


def _interface():
    mesh = c3.small_channel()
    fluid, fmap = fsi3d.region_submesh_3d(mesh, "fluid")
    solid, smap = fsi3d.region_submesh_3d(mesh, "solid")
    return fsi3d._Interface(QuadraticMesh3D(fluid), fmap, smap, QuadraticMesh3D(solid)), QuadraticMesh3D(fluid), \
        QuadraticMesh3D(solid)


def test_the_transfer_loads_the_solid_node_at_the_same_place():
    iface, fluid_q, solid_q = _interface()
    assert len(iface.midpoints) > 0 and len(iface.solid_nodes) == len(iface.nodes)
    gap = np.asarray(fluid_q.nodes)[iface.nodes] - np.asarray(solid_q.nodes)[iface.solid_nodes]
    assert np.max(np.abs(gap)) == 0.0
    assert np.all(iface.solid_midpoints >= solid_q.linear_mesh.num_nodes)
    F = np.random.default_rng(1).standard_normal((len(iface.nodes), 3))
    nodes, load = iface.transfer(F)
    assert np.array_equal(nodes, iface.solid_nodes) and np.array_equal(load, F)


def test_t_midpoints_take_the_mean_of_their_ends():
    iface, _f, _s = _interface()
    v = np.zeros((len(iface.vertices), 3))
    v[0] = (1.0, 2.0, 3.0)
    T = iface.interpolate(v)
    k = len(iface.vertices)
    touching = np.any(iface.ends == 0, axis=1)
    assert np.allclose(T[k:][touching], 0.5 * v[0], rtol=0, atol=0)
    assert np.allclose(T[k:][~touching], 0.0, rtol=0, atol=0)


@pytest.mark.parametrize("nu", [0.3, 0.49])
def test_p_a_pressure_on_a_cube_has_the_closed_form(nu, record_property):
    error, result = c3.run_pressure_cube(nu)
    record_property("relative_error", error)
    assert error <= 1e-6, error
    assert len(result.coupling_history) <= 5


def test_c_a_compliant_layer_matches_the_2d_section(record_property):
    out = c3.run_compliant_layer()
    for key, bound in (("uy_mid", 2e-2), ("uy_max", 2e-2), ("inflow_pressure", 1e-2)):
        record_property(key, out["relative_difference"][key])
        assert out["relative_difference"][key] <= bound, (key, out)


def _affine(points):
    A = np.array([[0.3, -0.1, 0.2], [0.05, 0.4, -0.3], [-0.2, 0.1, 0.25]])
    return points @ A.T + np.array([0.01, -0.02, 0.03])


def _perturbed_grid():
    """A Kuhn grid with its interior nodes moved at random: element volumes from 0.26 to 1 of the largest."""
    nodes, tets = c3.kuhn_grid(np.linspace(0, 1, 6), np.linspace(0, 1, 6), np.linspace(0, 1, 6))
    tets = c3._orient(nodes, tets)
    inner = np.all((nodes > 1e-9) & (nodes < 1 - 1e-9), axis=1)
    nodes = nodes.copy()
    nodes[inner] += 0.02 * np.random.default_rng(0).standard_normal((int(inner.sum()), 3))
    return Mesh3D(nodes, tets)


def _affine_error(mesh, weighting):
    boundary = np.unique(mesh.outward_boundary_faces())
    held = np.zeros((mesh.num_nodes, 3), dtype=bool)
    held[boundary] = True
    exact = _affine(np.asarray(mesh.nodes))
    motion = fsi3d._Extension(mesh, held, weighting).motion(np.where(held, exact, 0.0))
    return float(np.max(np.abs(motion - exact)) / np.max(np.abs(exact)))


@pytest.mark.parametrize("weighting,mesh", [("uniform", "perturbed"), ("uniform", "grid"), ("volume", "grid")])
def test_extension_reproduces_an_affine_motion(weighting, mesh, record_property):
    if mesh == "perturbed":
        fluid = _perturbed_grid()
        volumes = fluid.volumes()
        assert np.ptp(volumes) > 0.5 * volumes.max()
    else:
        nodes, tets = c3.kuhn_grid(np.linspace(0, 1, 5), np.linspace(0, 0.5, 4), np.linspace(0, 0.3, 4))
        fluid = Mesh3D(nodes, tets)
    error = _affine_error(fluid, weighting)
    record_property("relative_error", error)
    assert error <= 1e-12, error


def test_volume_stiffness_is_not_affine_on_unequal_volumes(record_property):
    """The registered affine gate does not hold for the 1/volume stiffness on unequal volumes: a node's equation
    sums its hat function's element gradients unweighted by volume, which do not cancel. Recorded (2.5e-2 here),
    and checked to be well above rounding so that a change of the operator shows."""
    error = _affine_error(_perturbed_grid(), "volume")
    record_property("relative_error", error)
    assert error > 1e-6, error


def test_extension_slides_in_a_slip_plane():
    """A component left free on a face is not held: an in-plane affine motion of the interface moves the slip
    faces' nodes in their plane, and their held normal component stays zero."""
    nodes, tets = c3.kuhn_grid(np.linspace(0, 1, 5), np.linspace(0, 1, 5), np.linspace(0, 0.2, 3))
    mesh = Mesh3D(nodes, tets)
    boundary = np.unique(mesh.outward_boundary_faces())
    on_side = (np.abs(nodes[:, 2]) < 1e-12) | (np.abs(nodes[:, 2] - 0.2) < 1e-12)
    held = np.zeros((mesh.num_nodes, 3), dtype=bool)
    held[boundary] = True
    held[on_side & ~((np.abs(nodes[:, 0]) < 1e-12) | (np.abs(nodes[:, 0] - 1) < 1e-12)
                     | (np.abs(nodes[:, 1]) < 1e-12) | (np.abs(nodes[:, 1] - 1) < 1e-12)), :2] = False
    exact = np.column_stack([0.1 * nodes[:, 1], -0.05 * nodes[:, 0], np.zeros(len(nodes))])
    motion = fsi3d._Extension(mesh, held, "uniform").motion(np.where(held, exact, 0.0))
    assert np.max(np.abs(motion - exact)) <= 1e-12 * np.max(np.abs(exact))
    assert np.max(np.abs(motion[on_side, 2])) == 0.0


def test_the_residual_force_is_the_solvers_momentum_residual():
    fluid, _ = fsi3d.region_submesh_3d(c3.small_channel(), "fluid")
    bc = dict(c3.small_channel_conditions(0.05), interface=(0.0, 0.0, 0.0))
    flow = solve_navier_stokes_3d(fluid, mass_density=RHO, dynamic_viscosity=MU, prescribed_velocity=bc)
    residual, convective = fsi3d._momentum_residual(flow.mesh, flow.velocity, flow.pressure, RHO, MU)
    setup = common.Setup(flow.mesh, MU, bc, None, None)
    system = ns_common.System(setup, ns_common.density(flow.mesh, RHO))
    u = np.asarray(flow.velocity).ravel()
    assembled = setup.problem.A @ u + system.oseen(u) @ u + setup.problem.B.T @ np.asarray(flow.pressure)
    scale = np.max(np.abs(residual))
    assert np.max(np.abs(assembled - residual.ravel())) <= 1e-12 * scale
    assert np.max(np.abs(residual.ravel()[setup.free])) <= 1e-10 * scale
    # F4's identity: the held rows' forces sum to the convective integral
    held = residual.ravel()[setup.keys]
    sums = np.array([held[setup.keys % 3 == i].sum() for i in range(3)])
    drag = abs(fsi3d.fluid_boundary_force_3d(flow, "interface", mass_density=RHO, dynamic_viscosity=MU)[0])
    assert np.max(np.abs(sums - convective)) <= 1e-8 * drag


def test_coupled_state_balances_and_transfers_exactly(coupled, record_property):
    r = coupled
    assert r.coupling_history[-1] <= 1e-8 and len(r.coupling_history) <= 10
    total = r.fluid_interface_force.sum(axis=0)
    f1 = float(np.max(np.abs(r.interface_force.sum(axis=0) - total)) / np.linalg.norm(total))
    record_property("f1", f1)
    assert f1 <= 1e-13, f1
    # the fluid's interface force is minus its residual on the interface nodes of the returned flow, less, at the
    # interface nodes on another face (the floor's wall, the slip sides), that face's discrete traction share
    problem, _rest = _prepare(c3.small_channel())
    residual, _c = fsi3d._momentum_residual(r.flow.mesh, r.flow.velocity, r.flow.pressure, RHO, MU)
    nodes = np.asarray(r.fluid_interface_nodes)
    fluid_q = r.flow.mesh
    elsewhere = np.zeros(fluid_q.num_nodes, dtype=bool)
    for tag, faces in fluid_q.tagged_faces.items():
        if tag != "interface":
            elsewhere[np.asarray(faces).ravel()] = True
    inner = ~elsewhere[nodes]
    assert inner.any() and (~inner).any()
    assert np.allclose(r.fluid_interface_force[inner], -residual[nodes[inner]], rtol=1e-12, atol=0)
    share = fsi3d._wall_share(fluid_q, r.flow.velocity, r.flow.pressure, MU, problem.share_faces, problem.share_held)
    scale = np.max(np.abs(r.fluid_interface_force))
    assert np.max(np.abs(r.fluid_interface_force + residual[nodes] - share[nodes])) <= 1e-12 * scale
    assert np.max(np.abs(share[nodes[~inner]])) > 1e-6 * scale             # the shares are not nothing
    # solid equilibrium: the reactions balance the applied loads
    load_norm = np.linalg.norm(r.solid.applied_force)
    assert np.linalg.norm(r.solid.reaction_force.sum(axis=0) + r.solid.applied_force.sum(axis=0)) <= 1e-9 * load_norm
    applied = np.zeros((r.solid_mesh.num_nodes, 3))
    applied[r.interface_nodes] = r.interface_force
    assert np.array_equal(np.asarray(r.solid.applied_force), applied)
    assert r.units["interface_force"] == "N"


def test_aitken_reaches_the_same_state(coupled):
    other = _solve(coupling="aitken")
    a, b = np.asarray(coupled.solid.displacement), np.asarray(other.solid.displacement)
    assert np.max(np.abs(a - b)) <= 1e-6 * np.max(np.abs(a))


def test_an_unconverged_coupling_raises_with_its_history():
    with pytest.raises(FsiConvergenceError) as err:
        _solve(iteration_limit=1)
    assert len(err.value.history) == 2 and "did not converge in 1" in str(err.value)


def test_an_inverted_tetrahedron_is_refused(monkeypatch):
    """The extension's motion of the second iteration is pushed across a cell: the moved mesh inverts."""
    calls = []
    original = fsi3d._Extension.motion

    def pushed(self, values):
        out = original(self, values)
        calls.append(1)
        if len(calls) == 2:
            free = int(np.flatnonzero(~self.held[:, 0])[0])
            out[free, 0] += 1.0
        return out
    monkeypatch.setattr(fsi3d._Extension, "motion", pushed)
    with pytest.raises(FsiConvergenceError, match="inverts or collapses tetrahedron .* iteration 1") as err:
        _solve()
    assert len(err.value.history) == 1


def test_a_failed_solid_solve_is_a_coupling_error():
    with pytest.raises(FsiConvergenceError, match="solid solve failed") as err:
        _solve(youngs_modulus=0.5)
    assert type(err.value.__cause__).__name__ == "HyperelasticConvergenceError"


def _two_apart():
    nodes, tets = c3.kuhn_grid(np.linspace(0, 1, 3), np.linspace(0, 1, 2), np.linspace(0, 1, 2))
    far = nodes + np.array([5.0, 0.0, 0.0])
    mesh = Mesh3D(np.vstack([nodes, far]), np.vstack([tets, tets + len(nodes)]),
                  regions=np.repeat([0, 1], len(tets)), region_names=["fluid", "solid"])
    faces = mesh.outward_boundary_faces()
    return Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names,
                  tagged_faces={"wall": faces})


def _retagged(mesh, rename=None, extra_region=False):
    tagged = {(rename.get(k, k) if rename else k): v for k, v in mesh.tagged_faces.items()}
    regions, names = mesh.regions.copy(), list(mesh.region_names)
    if extra_region:
        far = np.flatnonzero(mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > 0.5)
        regions[far[regions[far] == 0]] = 2
        names.append("baffle")
    return Mesh3D(mesh.nodes, mesh.tets, regions=regions, region_names=names, tagged_faces=tagged)


@pytest.mark.parametrize("case,kw,error,words", [
    ("apart", {}, ValueError, "share no interface"),
    ("interface-tag", {}, ValueError, "reserved"),
    ("third-region", {}, ValueError, "baffle"),
    ("enclosed", dict(prescribed_velocity=dict(c3.small_channel_conditions(0.05), outflow=(0.0, 0.0, 0.0))),
     ValueError, "enclosed"),
    ("plain", dict(prescribed_velocity={"inflow": (0.1, 0.0, 0.0), "interface": (0.0, 0.0, 0.0)}), ValueError,
     "reserved"),
    ("plain", dict(prescribed_velocity={"ceiling": (0.0, 0.0, 0.0)}), ValueError, "ceiling"),
    ("plain", dict(prescribed_displacement={"floor": (0.0, 0.0, 0.0)}), ValueError, "floor"),
    ("plain", dict(prescribed_displacement={"interface": (0.0, 0.0, 0.0)}), ValueError, "interface"),
    ("plain", dict(prescribed_displacement={"wall": (0.0, 0.0)}), ValueError, "three components"),
    ("plain", dict(prescribed_displacement={"wall": (None, None, None)}), ValueError, "at least one"),
    ("plain", dict(mass_density=-1.0), ValueError, "mass_density"),
    ("plain", dict(dynamic_viscosity="1 Pa s"), TypeError, "dynamic_viscosity"),
    ("plain", dict(fluid_region="water"), ValueError, "water"),
    ("plain", dict(coupling="newton"), ValueError, "coupling"),
    ("plain", dict(mesh_stiffness="area"), ValueError, "mesh_stiffness"),
    ("plain", dict(iteration_limit=0), ValueError, "iteration_limit"),
    ("plain", dict(relative_tolerance=0.0), ValueError, "relative_tolerance"),
    ("plain", dict(solver="cg"), ValueError, "solver"),
], ids=["apart", "interface-tag", "third-region", "enclosed", "interface-velocity", "velocity-tag",
        "displacement-tag", "displacement-interface", "two-components", "all-free", "density", "text", "region",
        "coupling", "stiffness", "limit", "tolerance", "solver"])
def test_refusals(case, kw, error, words):
    mesh = {"apart": _two_apart, "interface-tag": lambda: _retagged(c3.small_channel(), {"outflow": "interface"}),
            "third-region": lambda: _retagged(c3.small_channel(), extra_region=True)}.get(case, c3.small_channel)()
    if case == "apart":
        kw = dict(prescribed_velocity={}, prescribed_displacement={"wall": (0.0, 0.0, 0.0)})
    with pytest.raises(error, match=words):
        _solve(mesh, **kw)


def test_a_mesh_without_regions_is_refused():
    nodes, tets = c3.kuhn_grid(np.linspace(0, 1, 2), np.linspace(0, 1, 2), np.linspace(0, 1, 2))
    with pytest.raises(ValueError, match="regions"):
        _solve(Mesh3D(nodes, tets))


def test_direct_above_the_warning_size_warns_with_the_memory(monkeypatch):
    monkeypatch.setattr(fsi3d, "DIRECT_WARNING_UNKNOWNS", 100)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        with pytest.raises(FsiConvergenceError):
            _solve(iteration_limit=1)
    messages = [str(w.message) for w in caught if issubclass(w.category, ResourceWarning)]
    assert len(messages) == 1 and "GiB" in messages[0] and "gmres" in messages[0]
    assert fsi3d.estimated_direct_memory_gib(115_700) == pytest.approx(9.2)


def test_region_submesh_3d_tags_the_interface_outward():
    mesh = c3.small_channel()
    fluid, fmap = fsi3d.region_submesh_3d(mesh, "fluid")
    solid, smap = fsi3d.region_submesh_3d(mesh, "solid")
    fluid.check()
    solid.check()
    a = np.sort(fmap[fluid.tagged_faces["interface"]], axis=1)
    b = np.sort(smap[solid.tagged_faces["interface"]], axis=1)
    assert len(a) and np.array_equal(np.unique(a, axis=0), np.unique(b, axis=0))
    assert fluid.num_tets + solid.num_tets == mesh.num_tets


def test_fluid_boundary_force_3d_input_checks(coupled):
    with pytest.raises(ValueError, match="NavierStokes3DResult"):
        fsi3d.fluid_boundary_force_3d(coupled, "interface", mass_density=RHO, dynamic_viscosity=MU)
    with pytest.raises(ValueError, match="nowhere"):
        fsi3d.fluid_boundary_force_3d(coupled.flow, "nowhere", mass_density=RHO, dynamic_viscosity=MU)
    both = fsi3d.fluid_boundary_force_3d(coupled.flow, ("interface", "wall"), mass_density=RHO, dynamic_viscosity=MU)
    assert both.shape == (3,) and np.all(np.isfinite(both))


def _prepare(mesh, **kw):
    base = dict(mass_density=RHO, dynamic_viscosity=MU, prescribed_velocity=c3.small_channel_conditions(0.05),
                youngs_modulus=2e3, poisson_ratio=0.3, prescribed_displacement=SUPPORTS)
    base.update(kw)
    return fsi3d._prepare(mesh, **base)


def test_gmres_on_stretched_cells_warns_before_the_first_solve():
    """solve_navier_stokes_3d names the stretched-cell limit only after a GMRES stall; the coupling warns first."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _prepare(c3.small_channel(nz=10), solver="gmres")
    messages = [str(w.message) for w in caught if issubclass(w.category, UserWarning)
                and "as long as it is thick" not in str(w.message)]          # the solid's flat cells warn on their own
    assert len(messages) == 1 and "stretched" in messages[0] and "direct" in messages[0]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _prepare(c3.small_channel(), solver="gmres")                       # edge ratio within 4
        _prepare(c3.small_channel(nz=10))                                  # "direct": no warning
    assert not [w for w in caught if "stretched" in str(w.message)]


def test_a_free_normal_outflow_is_not_enclosed():
    """outflow (None, 0, 0) on a face normal to x leaves the normal velocity free: the fluid is open."""
    bc = dict(c3.small_channel_conditions(0.05), outflow=(None, 0.0, 0.0))
    _prepare(c3.small_channel(), prescribed_velocity=bc)
    with pytest.raises(ValueError, match="enclosed"):
        _prepare(c3.small_channel(), prescribed_velocity=dict(bc, outflow=(0.0, None, None)))


def test_load_steps_reach_the_same_state(record_property):
    _e1, one = c3.run_pressure_cube(0.3, p=2e4)
    _e3, three = c3.run_pressure_cube(0.3, p=2e4, load_steps=3)
    a, b = np.asarray(one.solid.displacement), np.asarray(three.solid.displacement)
    error = float(np.max(np.abs(a - b)) / np.max(np.abs(a)))
    record_property("relative_difference", error)
    assert error <= 1e-6, error
    assert len(three.load_step_histories) == 3 and three.coupling_history == three.load_step_histories[-1]
    with pytest.raises(ValueError, match="load_steps"):
        c3.run_pressure_cube(0.3, load_steps=0)


def test_a_squeezed_cell_warns(monkeypatch):
    _e, plain = c3.run_pressure_cube(0.3)
    assert 0.3 < plain.smallest_volume_ratio < 1.5
    monkeypatch.setattr(fsi3d, "SQUEEZE_WARNING", 2.0)
    with pytest.warns(UserWarning, match="squeezes a tetrahedron"):
        c3.run_pressure_cube(0.3)


# ----------------------------------------------------------------------------- mesh motion, warnings and messages

def test_an_outflow_with_a_free_normal_keeps_its_mesh_in_place():
    bc = dict(c3.small_channel_conditions(0.05), outflow=(None, 0.0, 0.0))
    problem, _rest = _prepare(c3.small_channel(), prescribed_velocity=bc)
    fluid = problem.fluid
    out = np.unique(fluid.tagged_faces["outflow"])
    assert np.all(problem.extension.held[out])                     # x (the normal) held too, not only y and z
    side = np.setdiff1d(np.unique(fluid.tagged_faces["side"]),
                        np.unique(np.concatenate([fluid.tagged_faces[t].ravel() for t in fluid.tagged_faces
                                                  if t != "side"])))
    assert len(side) and not np.any(problem.extension.held[side][:, :2]) and np.all(problem.extension.held[side][:, 2])


def test_a_moved_interface_edge_on_an_inflow_names_the_cause():
    m2 = c3.compliant_layer_2d(nx=8)
    prof = c3._channel_profile(0.01, 0.1)                           # negative below the floor, where the edge moves
    bc = {"inflow": lambda pts: np.column_stack([prof(pts[:, 1]), 0 * pts[:, 1], 0 * pts[:, 1]]),
          "wall": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    supports = {"base": (0.0, 0.0, 0.0), "ends": (0.0, None, None), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    with pytest.raises(ValueError, match="interface node that also lies on a fluid face with a prescribed velocity"
                                         r" \('inflow'"):
        fsi3d.solve_fsi_steady_3d(c3.slab(m2), mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=bc,
                                  youngs_modulus=1e4, poisson_ratio=0.3, prescribed_displacement=supports)


def test_an_unpaired_wetted_face_warns():
    with pytest.warns(UserWarning, match="fluid tag 'wet' lie on the solid's boundary but share no nodes.*zero traction"):
        _prepare(c3.unpaired_channel())


def test_a_thin_solid_warns_and_a_block_does_not():
    with pytest.warns(UserWarning, match="times as long as it is thick"):
        _prepare(c3.thin_solid_channel())
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _prepare(c3.small_channel())


def _arrays(result):
    out = {name: np.asarray(getattr(result, name)) for name in (
        "interface_nodes", "interface_force", "fluid_interface_nodes", "fluid_interface_force")}
    out.update(velocity=np.asarray(result.flow.velocity), pressure=np.asarray(result.flow.pressure),
               nodes=np.asarray(result.flow.mesh.nodes), displacement=np.asarray(result.solid.displacement),
               history=np.asarray([c for h in result.load_step_histories for c in h]))
    return out


def test_on_iteration_reports_every_iteration_and_changes_nothing():
    """The progress callback: one record per coupling iteration, the converged state at the end of each load step,
    and every array of the result bit for bit the same with and without it."""
    plain = _solve(load_steps=2)
    records = []
    watched = _solve(load_steps=2, on_iteration=records.append)
    a, b = _arrays(plain), _arrays(watched)
    for name in a:
        assert a[name].tobytes() == b[name].tobytes(), name
    assert [r["change"] for r in records] == [c for h in plain.load_step_histories for c in h]
    assert [(r["load_step"], r["load_steps"]) for r in records][-1] == (2, 2)
    done = [r for r in records if r["converged"]]
    assert [r["load_step"] for r in done] == [1, 2]
    assert np.asarray(done[-1]["solid"].displacement).tobytes() == a["displacement"].tobytes()
    assert np.asarray(done[-1]["flow"].velocity).tobytes() == a["velocity"].tobytes()
    assert np.asarray(done[-1]["interface_displacement"]).shape[1] == 3
    with pytest.raises(ValueError, match="on_iteration"):
        _solve(on_iteration=3)


def test_the_public_balance_helpers(coupled):
    """momentum_residual_3d sums to the convective integral and gives fluid_boundary_force_3d's force on a tag;
    traction_load_3d is the solver's load; edge_ratio_3d is the measure of the "gmres" warning."""
    flow = coupled.flow
    residual, convective = fsi3d.momentum_residual_3d(flow, mass_density=RHO, dynamic_viscosity=MU)
    assert np.allclose(residual.sum(axis=0), convective, rtol=0, atol=1e-12 * max(np.abs(residual).max(), 1e-300))
    nodes = np.unique(np.asarray(flow.mesh.tagged_faces["interface"]))
    force = fsi3d.fluid_boundary_force_3d(flow, ["interface"], mass_density=RHO, dynamic_viscosity=MU)
    assert np.asarray(force).tobytes() == (-residual[nodes].sum(axis=0)).tobytes()
    load = fsi3d.traction_load_3d(flow, {"outflow": (0.0, 0.0, -2.0)})
    corners = np.asarray(flow.mesh.nodes)[np.asarray(flow.mesh.tagged_faces["outflow"])[:, :3]]
    area = 0.5 * np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1).sum()
    assert load.shape == residual.shape and abs(load[:, 2].sum() + 2.0 * area) <= 1e-12 * area
    assert fsi3d.edge_ratio_3d(c3.small_channel()) <= fsi3d.EDGE_RATIO_LIMIT
    with pytest.raises(ValueError):
        fsi3d.momentum_residual_3d(coupled, mass_density=RHO, dynamic_viscosity=MU)


def test_the_boundary_force_with_the_neighbours_share_taken_out_is_the_interface_force(coupled):
    """fluid_boundary_force_3d with the flow's prescribed_velocity (the interface as a no-slip tag): the interface's
    force equals the sum of the coupling's fluid_interface_force (the same definition, F = -sum (R - N - B)) within
    1e-12 of its norm; without them it is the residual's sum, as before, and the two differ (the channel's walls
    and sides meet the interface)."""
    flow = coupled.flow
    velocity = dict(c3.small_channel_conditions(0.05), interface=(0.0, 0.0, 0.0))
    shared = fsi3d.fluid_boundary_force_3d(flow, "interface", mass_density=RHO, dynamic_viscosity=MU,
                                           prescribed_velocity=velocity)
    total = np.asarray(coupled.fluid_interface_force).sum(axis=0)
    assert np.max(np.abs(shared - total)) <= 1e-12 * np.linalg.norm(total)
    plain = fsi3d.fluid_boundary_force_3d(flow, "interface", mass_density=RHO, dynamic_viscosity=MU)
    residual, _c = fsi3d.momentum_residual_3d(flow, mass_density=RHO, dynamic_viscosity=MU)
    nodes = np.unique(np.asarray(flow.mesh.tagged_faces["interface"]))
    assert np.asarray(plain).tobytes() == (-residual[nodes].sum(axis=0)).tobytes()
    assert np.max(np.abs(plain - shared)) > 1e-6 * np.linalg.norm(total)
    with pytest.raises(ValueError, match="not a face tag"):
        fsi3d.fluid_boundary_force_3d(flow, "interface", mass_density=RHO, dynamic_viscosity=MU,
                                      prescribed_velocity={"nowhere": (0.0, 0.0, 0.0)})


def test_thin_cell_ratio_is_the_measure_of_the_thin_solid_warning():
    """thin_cell_ratio_3d is the engine's thin-solid measure: the flat solid of thin_solid_channel is above
    THIN_CELL_RATIO (and warns), the small channel's block below it."""
    for mesh, above in ((c3.thin_solid_channel(), True), (c3.small_channel(), False)):
        solid, _m = fsi3d.region_submesh_3d(mesh, "solid")
        assert (fsi3d.thin_cell_ratio_3d(solid) > fsi3d.THIN_CELL_RATIO) is above
        assert fsi3d.thin_cell_ratio_3d(QuadraticMesh3D(solid)) == fsi3d.thin_cell_ratio_3d(solid)
