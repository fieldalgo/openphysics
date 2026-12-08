# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D eddy currents with solver="hx-pcg" against the direct solve: the pre-registered gates that were met
(fixed before code and results) on a subset of the 15 judged mesh-and-frequency configurations.

(a) per column max |B_hx - B_direct| <= 1e-10 max |B_direct|; (b) max |Z_hx - Z_direct| <= 1e-10 max |Z_direct|
and the loss per column within 1e-10; (c) the path is "hx-pcg" with at least one correction in every
column. Each mesh is pinned to the judged one by its SHA-256 (nodes <f8 then tetrahedra <i8). All 15
configurations met the gates; the records are in the documentation. The last test is from the second
registered study (large graded meshes): its smallest mesh, compared with the direct solve.

The wire meshes are pinned on Linux as above. Gmsh does not promise the same mesh on another OS, so on macOS
and Windows ``test_wire_three_skin_depths`` solves on the judged meshes stored in ``platform_values/`` (each
asserted to hash to its pin): it exercises the solvers on the Linux meshes there, not that platform's Gmsh
path, whose counts are recorded, not asserted. The gates are unchanged.
"""
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin.eddy_current3d import Conductor, StrandedCoil, region_conductivity, solve_eddy_current_3d
from galerkin.magnetostatics3d import curl_current_density
from magnetostatics3d_cases import (TRANSFORMER, faces_between, gmsh_command, mesh_sha256, region_faces,
                                    transformer_mesh, transformer_winding_field, wire_mesh)
from platform_values import registered_mesh3d

pytest.importorskip("pyamg")
needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")

WIRE = dict(a=0.006, b=0.02, sigma=5.8e7)
WIRE_MESH = {2.0: "3dc76189db6b533eb381823a87ebde3b1a629c43a7074edf9b26a13aa724c97c",
             0.5: "97fad870b5fd6478f7f847069e19f2b37882d3d86ec66381420856d8feb2def4",
             0.2: "b3294e73669b57eeb6d13889f164a4c5e8c27d4ed7d096cdad2cb1c9176389b8"}
STORED = Path(__file__).parent / "platform_values"


def wire_registered_mesh(ratio):
    """The judged wire mesh for delta/a = ratio: skin layers delta/4 * 0.7, core a/3 * 0.7."""
    g = WIRE
    skin = ratio * g["a"] / 4 * 0.7
    return wire_mesh(g["a"], g["b"], skin, skin, g["a"] / 3 * 0.7, 1)


def wire_file(ratio):
    return f"wire_delta_over_a_{ratio}.npz"


def _compare(mesh, kw):
    d = solve_eddy_current_3d(mesh, **kw)
    h = solve_eddy_current_3d(mesh, solver="hx-pcg", **kw)
    info = h.solver_info
    k = d.magnetic_flux_density.shape[-1]
    assert info["path"] == "hx-pcg", info
    assert len(info["corrections"]) == k and all(c >= 1 for c in info["corrections"])
    for j in range(k):
        Bd, Bh = d.magnetic_flux_density[..., j], h.magnetic_flux_density[..., j]
        assert np.abs(Bh - Bd).max() <= 1e-10 * np.abs(Bd).max()
        assert abs(h.dissipated_power[j] / d.dissipated_power[j] - 1) <= 1e-10
    assert np.abs(h.impedance - d.impedance).max() <= 1e-10 * np.abs(d.impedance).max()


@needs_gmsh
@pytest.mark.parametrize("ratio", [2.0, 0.5, 0.2])
def test_wire_three_skin_depths(ratio, record_property):
    """Judged: dB 3.3e-14, 6.4e-14, 1.7e-13; 59, 83, 111 iterations (delta/a = 2, 0.5, 0.2)."""
    g = WIRE
    delta = ratio * g["a"]
    mesh = registered_mesh3d(lambda: wire_registered_mesh(ratio), WIRE_MESH[ratio], STORED / wire_file(ratio),
                             record_property, f"wire_{ratio}")
    term = (faces_between(mesh, "z0", 0, g["a"]), faces_between(mesh, "z1", 0, g["a"]))
    _compare(mesh, dict(angular_frequency=2 / (mu_0 * g["sigma"] * delta ** 2),
                        electrical_conductivity=region_conductivity(mesh, {"wire": g["sigma"]}),
                        flux_walls=["z0", "z1", "side"], conductors=[Conductor("wire", term)]))


@needs_gmsh
@pytest.mark.slow
def test_transformer_two_ports_s04():
    """S2, wire at 1 V and toroid at 1 A, delta/r_w = 3. Judged: dB 3.4e-13 / 2.6e-13, 124 / 122 iterations."""
    g = TRANSFORMER
    mesh = transformer_mesh(0.4)
    assert mesh_sha256(mesh) == "ddc7e493f3affbd6929487c1c24a5a1ffebb96c63de77a2b5bfc0de0791cd860"
    term = (region_faces(mesh, "wire", "z0"), region_faces(mesh, "wire", "z1"))
    _compare(mesh, dict(angular_frequency=2 / (mu_0 * g["sigma"] * (3.0 * g["r_w"]) ** 2),
                        electrical_conductivity=region_conductivity(mesh, {"wire": g["sigma"]}),
                        flux_walls=["z0", "z1", "side"], conductors=(Conductor("wire", term),),
                        stranded_coils=(StrandedCoil(curl_current_density(mesh, transformer_winding_field), 0.0),)))


@needs_gmsh
@pytest.mark.slow
def test_graded_sphere_wall_field_s075():
    """The conducting sphere of E1 at a/delta = 3 with the wall-field excitation on a graded 3D mesh (58,939
    cotree unknowns), against the direct solve: (a) B, (b) loss and dipole moment within 1e-10, (c) the hx-pcg
    path. Judged: dB 1.4e-12, 145 iterations; hx-pcg 15 s and 0.36 GB against 89 s and 2.4 GB direct."""
    from refsol.eddy_current_3d import sphere_fields
    from galerkin.core.tets import tet_gradients
    from galerkin._magnetostatics3d_common import EDGE_HEADS as _J, EDGE_TAILS as _I
    from magnetostatics3d_cases import conducting_sphere_mesh
    a, half, sigma, b0 = 0.1, 0.2, 5.8e7, 1e-3
    delta = a / 3.0
    omega = 2 / (mu_0 * sigma * delta ** 2)
    kw = dict(radius=a, electrical_conductivity=sigma, frequency=omega / (2 * np.pi), magnetic_flux_density=b0)
    mesh = conducting_sphere_mesh(a, half, min(a / 5, delta / 3) * 0.75, a / 2 * 0.75)
    assert mesh_sha256(mesh) == "352f3b72ec82fa637a877580a3681dedcf58701d05566742122be0e7ef301893"
    args = dict(angular_frequency=omega, electrical_conductivity=region_conductivity(mesh, {"sphere": sigma}),
                flux_walls=["box"], wall_vector_potential=lambda p: np.conj(sphere_fields(p, **kw).magnetic_vector_potential))
    g, vol = tet_gradients(mesh)
    inside = mesh.regions == 0
    q = np.full((4, 4), 0.1381966011250105)
    np.fill_diagonal(q, 0.5854101966249685)

    def moment(r):
        W = ((q[None, :, _I, None] * g[inside][:, None, _J, :] - q[None, :, _J, None] * g[inside][:, None, _I, :])
             * r.space.signs[inside][:, None, :, None])
        E = np.einsum("tqed,te->tqd", W, r.electric_field[r.space.tet_edges[inside], 0])
        pts = np.einsum("qa,tad->tqd", q, mesh.nodes[mesh.tets[inside]])
        return complex(0.5 * np.sum(vol[inside, None] / 4 * np.cross(pts, sigma * E)[:, :, 2]))
    d = solve_eddy_current_3d(mesh, **args)
    h = solve_eddy_current_3d(mesh, solver="hx-pcg", **args)
    assert h.solver_info["path"] == "hx-pcg" and h.solver_info["corrections"][0] >= 1, h.solver_info
    Bd = d.magnetic_flux_density
    assert np.abs(h.magnetic_flux_density - Bd).max() <= 1e-10 * np.abs(Bd).max()
    assert abs(h.dissipated_power[0] / d.dissipated_power[0] - 1) <= 1e-10
    assert abs(moment(h) / moment(d) - 1) <= 1e-10
