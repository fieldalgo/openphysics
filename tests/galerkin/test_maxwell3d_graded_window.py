# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d on a guide with sharp metal edges: a symmetric inductive window against mode matching.

Guide 0.02 x 0.01 m, TE10 at 1.5 times its cutoff, a window 0.01 m wide and 0.002 m thick between 0.02 m of guide. The
reference matches the TE_m0 modes of the guide and of the window at the window's faces and shares no code with galerkin.
The field is singular at the four edges, so elements that are small there and large elsewhere reach with few unknowns
what even elements need many for (docs/packages/galerkin/maxwell3d.md, Sharp metal edges).
"""
import numpy as np
import pytest

import test_maxwell3d as tm
from galerkin.maxwell3d import solve_time_harmonic_electric_field_3d
from galerkin.mesh3d import Mesh3D, box_mesh

A, B, OPENING, THICKNESS, LENGTH = 0.02, 0.01, 0.01, 0.002, 0.02
K0 = 1.5*np.pi/A


def mode_matching(modes):
    """S11 and S21 at the ports, from ``modes`` odd modes in the window and twice as many in the guide."""
    guide = (2*np.arange(2*modes) + 1)*np.pi/A
    window = (2*np.arange(modes) + 1)*np.pi/OPENING
    g, h = np.sqrt(K0**2 - guide**2 + 0j), np.sqrt(K0**2 - window**2 + 0j)

    def overlap(q):
        return OPENING*np.sinc(q*OPENING/(2*np.pi))

    coupling = (overlap(guide[:, None] - window) + overlap(guide[:, None] + window))/np.sqrt(A*OPENING)
    half = h*THICKNESS/2
    reflected = []
    for slope in (h*np.tan(half), -h/np.tan(half)):           # field even, then odd, about the middle of the window
        field = np.linalg.solve(np.diag(slope) + 1j*coupling.T @ (g[:, None]*coupling), 2j*g[0]*coupling[0])
        reflected.append(coupling[0] @ field - 1)
    even, odd = reflected
    return np.array([even + odd, even - odd])/2*np.exp(2j*g[0].real*LENGTH)


def sizes(length, sharp_start, sharp_end, near, far):
    """Element sizes along a segment: ``near`` at a sharp end, 1.6 times more with each element, at most ``far``."""
    count = 1
    while True:
        grow = np.minimum(near*1.6**np.arange(count), far)
        if sharp_start and sharp_end:
            out = np.concatenate([grow[:(count + 1)//2], grow[:count//2][::-1]])
        else:
            out = grow if sharp_start else grow[::-1]
        if out.sum() >= length*(1 - 1e-9):
            return out*length/out.sum()
        count += 1


def window_mesh(x_sizes, z_sizes, across):
    planes = [np.concatenate([[0.0], np.cumsum(s)]) for s in (x_sizes, np.full(across, B/across), z_sizes)]
    even = box_mesh(1.0, 1.0, 1.0, *(len(p) - 1 for p in planes))
    index = np.rint(even.nodes*[len(p) - 1 for p in planes]).astype(int)
    nodes = np.stack([p[index[:, axis]] for axis, p in enumerate(planes)], axis=1)
    x, _, z = nodes[even.tets].mean(axis=1).T
    metal = (z > LENGTH) & (z < LENGTH + THICKNESS) & (abs(x - A/2) > OPENING/2)
    used, tets = np.unique(even.tets[~metal], return_inverse=True)
    nodes, tets = nodes[used], tets.reshape(-1, 4)
    faces = np.sort(tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]], axis=2).reshape(-1, 3)
    _, first, count = np.unique(faces, axis=0, return_index=True, return_counts=True)
    first = first[count == 1]
    faces, corners = faces[first], nodes[faces[first]]
    normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    inward = np.einsum("fd,fd->f", normal, nodes[tets[first//4]].mean(axis=1) - corners[:, 0]) > 0
    faces[inward] = faces[inward][:, [0, 2, 1]]
    ends = [np.all(abs(corners[:, :, 2] - z) < 1e-9, axis=1) for z in (0.0, 2*LENGTH + THICKNESS)]
    return Mesh3D(nodes, tets, tagged_faces={"in": faces[ends[0]], "out": faces[ends[1]],
                                             "wall": faces[~ends[0] & ~ends[1]]})


def scattering_error(mesh, order):
    result = solve_time_harmonic_electric_field_3d(
        mesh, frequency=K0*tm.C0/(2*np.pi), relative_permittivity=1.0, port_faces=["in", "out"], driven_port="in",
        element_order=order)
    return float(np.max(np.abs(result.scattering_parameter - mode_matching(80))))


def graded(near, far):
    side = (A - OPENING)/2
    x = [sizes(side, False, True, near, far), sizes(OPENING, True, True, near, far), sizes(side, True, False, near, far)]
    z = [sizes(LENGTH, False, True, near, far), sizes(THICKNESS, True, True, near, far),
         sizes(LENGTH, True, False, near, far)]
    return window_mesh(np.concatenate(x), np.concatenate(z), max(2, round(B/far)))


def test_the_reference_converges_and_conserves_power():
    coarse, fine = mode_matching(40), mode_matching(80)
    assert abs(np.sum(np.abs(fine)**2) - 1) <= 1e-12
    assert np.max(np.abs(fine - coarse)) <= 2e-5


@pytest.mark.parametrize("order, near, far, bound", ((1, 0.25e-3, 2.5e-3, 0.035), (2, 1e-3, 5e-3, 0.012),
                                                     (2, 0.25e-3, 5e-3, 0.003)))
def test_a_mesh_graded_to_the_edges_beats_an_even_one(order, near, far, bound, record_property):
    """Bounds with margin over 0.0245, 0.0078 and 0.0011 measured; even elements of 2 mm give 0.101 and 0.021."""
    error = scattering_error(graded(near, far), order)
    record_property("error", error)
    assert error <= bound


def test_even_elements_are_far_off_at_a_similar_count():
    even = window_mesh(np.full(10, 2e-3), np.full(21, 2e-3), 5)
    assert len(graded(1e-3, 5e-3).tets) < len(even.tets)
    assert scattering_error(even, 2) > 1.5*scattering_error(graded(1e-3, 5e-3), 2)
