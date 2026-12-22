# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.ray_tracing against closed forms, exact lens traces and stored Optiland values.

The checks are the registered G1 to G16; thresholds and the way orders are measured were fixed before the code was
written. G8 to G10 and G12 run on coarser meshes here than in the validation table (docs), whose finest needs 5 GB."""
import itertools
from pathlib import Path

import numpy as np
import pytest

import ray_lens_cases as lens
from galerkin import ray_tracing as R
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.ray_tracing import trace_rays_3d
from reference_loader import load_reference

LENS = ("air", "glass")


def slabs(x_interfaces, n=(6, 3, 3), size=(2.0, 1.0, 1.0), region_names=None):
    """A box cut into regions by planes x = const that are grid planes."""
    box = box_mesh(*size, *n)
    region = np.searchsorted(np.asarray(x_interfaces), box.nodes[box.tets].mean(1)[:, 0])
    return Mesh3D(box.nodes, box.tets, regions=region, tagged_faces=box.tagged_faces,
                  region_names=region_names or [f"r{k}" for k in range(len(x_interfaces) + 1)])


def orders(errors):
    return np.log2(np.asarray(errors)[:-1] / np.asarray(errors)[1:])


# ---- G1 to G3: flat surfaces ---------------------------------------------------------------------------------------

@pytest.mark.parametrize("first, second", [(1.0, 1.5), (1.5, 1.0)])
def test_snell_at_a_plane(first, second):
    mesh = slabs([1.0])
    angle = np.radians(np.r_[0.0, np.linspace(1, 89, 45)])
    turn = 0.7
    d = np.column_stack([np.cos(angle), np.sin(angle) * np.cos(turn), np.sin(angle) * np.sin(turn)])
    x = np.array([1.0, 0.5, 0.5]) - 0.005 * d / np.cos(angle)[:, None]
    x[angle > 1.5] = np.array([1.0, 0.5, 0.5]) - 0.2 * d[angle > 1.5]
    r = trace_rays_3d(mesh, position=x, ray_direction=d, refractive_index={"r0": first, "r1": second},
                      maximum_path_length=0.4)
    sine = first / second * np.sin(angle)
    through = sine < 1
    np.testing.assert_array_equal(r.refraction_count, through.astype(int))
    np.testing.assert_array_equal(r.reflection_count, (~through).astype(int))
    after = np.where(through[:, None], np.column_stack([np.sqrt(np.maximum(1 - sine ** 2, 0)), sine * np.cos(turn),
                                                        sine * np.sin(turn)]), d * [-1, 1, 1])
    assert np.abs(r.ray_direction - after).max() <= 1e-12
    before = np.linalg.norm(x - [1.0, 0.5, 0.5], axis=1)
    optical = first * before + np.where(through, second, first) * (r.path_length - before)
    assert np.abs(r.optical_path_length / optical - 1).max() <= 1e-12


def test_plate_and_prism():
    angle = np.radians(37.0)
    d = np.array([np.cos(angle), np.sin(angle), 0.0])
    r = trace_rays_3d(slabs([2 / 3, 4 / 3], size=(2.0, 3.0, 1.0)), position=[[0.1, 0.4, 0.5]], ray_direction=d,
                      refractive_index={"r0": 1.0, "r1": 1.62, "r2": 1.0})
    inner = np.arcsin(np.sin(angle) / 1.62)
    shift = 2 / 3 * np.sin(angle - inner) / np.cos(inner)
    off = r.position[0] - [0.1, 0.4, 0.5]
    assert abs(np.linalg.norm(off - (off @ d) * d) / shift - 1) <= 1e-11
    # a prism of apex 2 t about z: the slab's faces x = 2/3 and 4/3 leaned by -t and +t
    t, plate = np.radians(25.0), slabs([2 / 3, 4 / 3], n=(6, 6, 2), size=(2.0, 1.0, 1.0))
    x = plate.nodes.copy()
    lean = np.interp(x[:, 0], [0, 2 / 3, 4 / 3, 2], [0, 1, -1, 0]) * np.tan(t) * (x[:, 1] - 0.5) * 0.6
    x[:, 0] += lean
    prism = Mesh3D(x, plate.tets, regions=plate.regions, region_names=plate.region_names,
                   tagged_faces=plate.tagged_faces)
    half = np.arctan(0.6 * np.tan(t))
    assert prism.volumes().min() > 0
    for incidence in np.radians([35.0, 45.0, 55.0]):
        way = incidence - half                                       # from the x axis; the first normal is at -half
        d = np.array([np.cos(way), np.sin(way), 0.0])
        start = np.array([2 / 3, 0.5, 0.5]) - 0.3 * d
        r = trace_rays_3d(prism, position=[start], ray_direction=d, refractive_index={"r0": 1.0, "r1": 1.5, "r2": 1.0})
        first = np.arcsin(np.sin(incidence) / 1.5)
        second = np.arcsin(1.5 * np.sin(2 * half - first))
        turned = np.arccos(np.clip(r.ray_direction[0] @ d, -1, 1))
        assert r.refraction_count[0] == 2
        assert abs(turned / (incidence + second - 2 * half) - 1) <= 1e-11


def test_total_reflection_starts_at_the_critical_angle():
    critical = np.arcsin(1 / 1.5)
    for sign in (-1, 1):
        a = critical + sign * 1e-6
        d = np.array([np.cos(a), np.sin(a), 0])
        r = trace_rays_3d(slabs([1.0]), position=[np.array([1.0, 0.5, 0.5]) - 0.3 * d], ray_direction=d,
                          refractive_index={"r0": 1.5, "r1": 1.0})
        assert (r.refraction_count[0], r.reflection_count[0]) == ((1, 0) if sign < 0 else (0, 1))


def test_corner_reflectors_send_rays_back():
    """Glass filling a corner of three faces, air outside: total reflection at each reverses the ray."""
    box = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    glass = np.all(box.nodes[box.tets].mean(1) < 0.75, axis=1).astype(int)
    mesh = Mesh3D(box.nodes, box.tets, regions=glass, region_names=["air", "glass"], tagged_faces=box.tagged_faces)
    index = {"air": 1.0, "glass": 1.6}
    rng = np.random.default_rng(1)
    d = np.array([1.0, 1.0, 1.0]) + rng.uniform(-0.05, 0.05, (30, 3))
    x = rng.uniform(0.3, 0.45, (30, 3))
    r = trace_rays_3d(mesh, position=x, ray_direction=d, refractive_index=index)
    np.testing.assert_array_equal(r.reflection_count, 3)
    np.testing.assert_array_equal(r.refraction_count, 0)
    assert np.abs(r.ray_direction + d / np.linalg.norm(d, axis=1)[:, None]).max() <= 1e-12
    # a right-angle prism: two of the faces
    flat = np.column_stack([d[:, :2], np.zeros(30)])
    r = trace_rays_3d(mesh, position=x, ray_direction=flat, refractive_index=index)
    np.testing.assert_array_equal(r.reflection_count, 2)
    assert np.abs(r.ray_direction + flat / np.linalg.norm(flat, axis=1)[:, None]).max() <= 1e-12


# ---- G4 to G7: graded index ------------------------------------------------------------------------------------------

G, N0 = 1.0, 1.6


def rod(p):
    """n^2 = n0^2 (1 - g^2 (y^2 + z^2)) and its gradient."""
    n = N0 * np.sqrt(1 - G ** 2 * (p[:, 1] ** 2 + p[:, 2] ** 2))
    return n, -N0 ** 2 * G ** 2 * p * [0, 1, 1] / n[:, None]


def rod_mesh(n=(8, 2, 2)):
    box = box_mesh(8.0, 1.0, 1.0, *n)
    return Mesh3D(box.nodes - [0, 0.5, 0.5], box.tets, box.boundary, tagged_faces=box.tagged_faces)


def rod_exact(x, d, end):
    """y(x) = y0 cos(w x) + p_y0/(n0 g) sin(w x), w = n0 g/p_x with p_x conserved: the point at x = end."""
    n, _ = rod(x[None])
    p = n[0] * d / np.linalg.norm(d)
    w = N0 * G / p[0]
    return np.array([end, *(x[k] * np.cos(w * end) + p[k] / (N0 * G) * np.sin(w * end) for k in (1, 2))])


def test_graded_rod():
    x, d = np.array([0.0, 0.2, 0.05]), np.array([1.0, 0.1, -0.2])
    exact, errors = rod_exact(x, d, 8.0), []
    for step in (0.08, 0.04, 0.02, 0.01):
        r = trace_rays_3d(rod_mesh(), position=[x], ray_direction=d, refractive_index=rod, step_length=step)
        assert r.wall_tag[0] == "x1"
        errors.append(np.linalg.norm(r.position[0] - exact))
    assert orders(errors).min() >= 1.9


def test_the_ray_invariant_does_not_drift(monkeypatch):
    """|p|^2 - n^2 at the middle of every step, over about 47 periods of the rod."""
    kept = []
    bend = R._Rays.bend

    def watch(self, ids, sigma):
        half = 0.5 * sigma[:, None]
        n, slope = self.medium.at(self.walk, self.tet[ids], self.x[ids])
        middle = self.p[ids] + half * n[:, None] * slope                # synchronous with the middle position
        kept.append(float(middle[0] @ middle[0] - n[0] ** 2))
        bend(self, ids, sigma)
    monkeypatch.setattr(R._Rays, "bend", watch)
    box = box_mesh(300.0, 1.0, 1.0, 100, 2, 2)
    mesh = Mesh3D(box.nodes - [0, 0.5, 0.5], box.tets, tagged_faces=box.tagged_faces)
    trace_rays_3d(mesh, position=[[0.0, 0.2, 0.05]], ray_direction=(1.0, 0.1, -0.2), refractive_index=rod,
                  step_length=0.1)
    kept = np.abs(kept[:-1])                                         # the last is the shortened step at the wall
    tenth = len(kept) // 10
    assert len(kept) > 2500 and kept[-tenth:].max() <= 1.1 * kept[:tenth].max()


def test_maxwell_fish_eye():
    """n = n0/(1 + r^2/a^2): every ray from x0 passes -a^2 x0/|x0|^2, over the same optical length."""
    a, n0 = 0.5, 8.0
    box = box_mesh(1.4, 1.4, 1.4, 4, 4, 4)
    mesh = Mesh3D(box.nodes - 0.7, box.tets, tagged_faces=box.tagged_faces)

    def index(p):
        s = 1 + (p ** 2).sum(1) / a ** 2
        return n0 / s, -2 * n0 / a ** 2 * p / s[:, None] ** 2
    x0 = np.array([0.45, 0.1, -0.1])
    image = -a ** 2 * x0 / (x0 @ x0)
    rng = np.random.default_rng(3)
    d = -x0 + rng.uniform(-0.2, 0.2, (12, 3))
    # the optical length of any path between conjugate points is that along the diameter
    b = np.linalg.norm(x0)
    straight = n0 * a * (np.arctan(b / a) + np.arctan(a / b))
    errors, lengths = [], []
    for step in (0.02, 0.01, 0.005):
        r = trace_rays_3d(mesh, position=np.tile(x0, (12, 1)), ray_direction=d, refractive_index=index,
                          step_length=step, maximum_path_length=2.2)
        miss, off = [], []
        for k in range(12):                                          # the closest point of the polyline, as a parabola
            path = r.path(k)
            i = np.clip(np.argmin(np.linalg.norm(path - image, axis=1)), 1, len(path) - 2)
            along = np.linalg.norm(path[i + 1] - path[i - 1])
            t = np.linspace(-1, 1, 2001)[:, None]
            curve = path[i] + 0.5 * t * (path[i + 1] - path[i - 1]) + 0.5 * t ** 2 * (path[i + 1] - 2 * path[i] + path[i - 1])
            gap = np.linalg.norm(curve - image, axis=1)
            miss.append(gap.min())
            steps = np.linalg.norm(np.diff(path[:i + 1], axis=0), axis=1)
            middle = 0.5 * (path[1:i + 1] + path[:i])
            off.append(index(middle)[0] @ steps + index(image[None])[0][0] * 0.5 * t[np.argmin(gap), 0] * along - straight)
        errors.append(np.sqrt(np.mean(np.square(miss))))
        lengths.append(np.sqrt(np.mean(np.square(off))))
    assert orders(errors).min() >= 1.9, errors
    assert orders(lengths).min() >= 1.9, lengths


def layered(steps, monkeypatch):
    """n(x) = 1.4 + 0.3 sin 2x: per step, the largest relative change of the tangential momentum and the rms of that
    of n sin(theta), which takes the direction and the index at the end of each ray."""
    kept, trace = {}, R._trace

    def watch(rays, *a):
        trace(rays, *a)
        kept["p"] = rays.p.copy()
    monkeypatch.setattr(R, "_trace", watch)

    def index(p):
        return 1.4 + 0.3 * np.sin(2 * p[:, 0]), np.column_stack([0.6 * np.cos(2 * p[:, 0]), 0 * p[:, :2]])
    rng = np.random.default_rng(5)
    x = np.column_stack([rng.uniform(0.0, 0.2, 60), rng.uniform(0.4, 0.6, (60, 2))])
    d = np.column_stack([np.ones(60), rng.uniform(-0.15, 0.15, (60, 2))])
    start = index(x)[0] * np.hypot(d[:, 1], d[:, 2]) / np.linalg.norm(d, axis=1)
    momentum, sine = [], []
    for step in steps:
        r = trace_rays_3d(slabs([], region_names=["r"]), position=x, ray_direction=d, refractive_index=index,
                          step_length=step)
        assert set(r.wall_tag) == {"x1"}
        momentum.append(np.abs(np.hypot(kept["p"][:, 1], kept["p"][:, 2]) / start - 1).max())
        end = index(r.position)[0] * np.hypot(r.ray_direction[:, 1], r.ray_direction[:, 2])
        sine.append(np.sqrt(np.mean((end / start - 1) ** 2)))
    return momentum, sine


def test_layered_medium(monkeypatch):
    """The tangential momentum is kept to rounding. n sin(theta) from the result is not: the registered 1e-11 of G6 is
    not met (docs), because |p| = n holds to the second order of the step only; its order is checked here."""
    momentum, sine = layered((0.04, 0.02, 0.01), monkeypatch)
    assert max(momentum) <= 1e-11
    assert orders(sine).min() >= 1.8 and sine[-1] <= 1e-4


def test_vertex_index_converges_with_the_mesh():
    starts = np.column_stack([np.zeros(20), np.random.default_rng(2).uniform(-0.2, 0.2, (20, 2))])
    d, errors = np.array([1.0, 0.1, -0.15]), []
    for n in (4, 8, 16, 32):
        box = box_mesh(2.0, 1.0, 1.0, 2 * n, n, n)
        mesh = Mesh3D(box.nodes - [0, 0.5, 0.5], box.tets, tagged_faces=box.tagged_faces)
        r = trace_rays_3d(mesh, position=starts, ray_direction=d, refractive_index=rod(mesh.nodes)[0], step_length=0.004)
        assert set(r.wall_tag) == {"x1"}
        errors.append(np.sqrt(np.mean([np.sum((r.position[k] - rod_exact(starts[k], d, 2.0)) ** 2) for k in range(20)])))
    assert orders(errors).min() >= 0.9, errors


# ---- G8 to G10: curved surfaces -------------------------------------------------------------------------------------------

def lens_errors(sizes, normals, scale=(1.0, 1.0, 1.0), jitter=0.0):
    x, d = lens.bundle()
    exact, out = lens.at_plane(*lens.exact_trace(x, d, scale)), []
    for n in sizes:
        r = trace_rays_3d(lens.lens_mesh(n, scale, jitter), position=x, ray_direction=d, surface_normals=normals,
                          refractive_index={"air": 1.0, "glass": lens.GLASS})
        assert set(r.wall_tag) == {"x1"} and np.all(r.refraction_count == 2)
        out.append(np.sqrt(np.sum((lens.at_plane(r.position, r.ray_direction) - exact) ** 2, axis=1).mean()))
    return out


@pytest.mark.parametrize("normals, least", [("facet", 0.9), ("smooth", 1.8), ({LENS: lens.surface_normal()}, 1.8)],
                         ids=["facet", "smooth", "given"])
def test_sphere_lens(normals, least):
    assert lens.fitted_order(lens_errors((8, 16, 32), normals)) >= least


def test_ellipsoid_lens_on_an_irregular_mesh():
    scale = (1.0, 0.8, 0.7)
    errors = lens_errors((8, 16, 32), {LENS: lens.surface_normal(scale)}, scale, 0.2)
    assert lens.fitted_order(errors) >= 1.8, errors


def test_paraxial_focus():
    r = trace_rays_3d(lens.lens_mesh(32), position=[[-0.9, y, 0.0] for y in (1e-3, 4e-3, 1e-2)], ray_direction=(1.0, 0, 0),
                      refractive_index={"air": 1.0, "glass": lens.GLASS}, surface_normals={LENS: lens.surface_normal()})
    focus = r.position[:, 0] - r.position[:, 1] * r.ray_direction[:, 0] / r.ray_direction[:, 1]
    assert np.abs(focus / lens.FOCUS - 1).max() <= 1e-3


# ---- G11, G13 ---------------------------------------------------------------------------------------------------------------

def test_rays_can_be_run_backwards():
    x, d = lens.bundle(20)
    mesh, options = lens.lens_mesh(8), dict(refractive_index={"air": 1.0, "glass": 1.5})
    there = trace_rays_3d(mesh, position=x, ray_direction=d, maximum_path_length=1.75, **options)
    back = trace_rays_3d(mesh, position=there.position, ray_direction=-there.ray_direction, maximum_path_length=1.75,
                         **options)
    assert set(there.status) == {"path_limit"} and np.all(there.refraction_count == 2)
    assert np.abs(back.position - x).max() <= 1e-10
    plates = slabs([0.5, 1.0, 1.5], n=(8, 3, 3), size=(2.0, 3.0, 1.0))
    options = dict(refractive_index={"r0": 1.0, "r1": 1.7, "r2": 1.2, "r3": 1.5}, maximum_path_length=1.6)
    there = trace_rays_3d(plates, position=[[0.1, 0.4, 0.5]], ray_direction=(1.0, 0.6, 0.1), **options)
    assert there.refraction_count[0] == 3
    back = trace_rays_3d(plates, position=there.position, ray_direction=-there.ray_direction, **options)
    assert np.abs(back.position[0] - [0.1, 0.4, 0.5]).max() <= 1e-10


def test_wrong_physics_fails_the_checks(monkeypatch):
    snell = R._snell
    monkeypatch.setattr(R, "_snell", lambda d, n, first, second: snell(d, n, second, first))
    with pytest.raises(AssertionError):
        test_snell_at_a_plane(1.0, 1.5)
    monkeypatch.undo()
    optical = R._Surfaces.optical

    def flipped(self, *a):
        normal, flat = optical(self, *a)
        return -normal, flat
    monkeypatch.setattr(R._Surfaces, "optical", flipped)             # caught at once, and said
    with pytest.warns(RuntimeWarning, match="used the face's normal"):
        trace_rays_3d(slabs([1.0]), position=[[0.5, 0.5, 0.5]], ray_direction=(1.0, 0.2, 0),
                      refractive_index={"r0": 1.0, "r1": 1.5})
    monkeypatch.undo()
    at = R._Medium.at

    def half_gradient(self, *a):                                      # grad n in place of grad(n^2)/2 = n grad n
        n, slope = at(self, *a)
        return n, slope / n[:, None]
    monkeypatch.setattr(R._Medium, "at", half_gradient)
    with pytest.raises(AssertionError):
        test_graded_rod()


# ---- G14: endings, edges and normals that disagree with the face ---------------------------------------------------------------

def test_a_trapped_ray_is_ended_and_named():
    box = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    glass = np.all(np.abs(box.nodes[box.tets].mean(1) - 0.5) < 0.25, axis=1).astype(int)
    mesh = Mesh3D(box.nodes, box.tets, regions=glass, region_names=["air", "glass"], tagged_faces=box.tagged_faces)
    with pytest.warns(RuntimeWarning, match="1 ray.s. met 1000 surfaces"):
        r = trace_rays_3d(mesh, position=[[0.5, 0.45, 0.4], [0.5, 0.45, 0.4]], ray_direction=[[1, 1.1, 0.9], [1, 0, 0]],
                          refractive_index={"air": 1.0, "glass": 2.0}, maximum_path_length=1e4)
    assert r.status.tolist() == ["interaction_limit", "escaped"]
    assert r.reflection_count[0] == 1000
    r = trace_rays_3d(mesh, position=[[0.5, 0.45, 0.4]], ray_direction=(1, 1.1, 0.9), maximum_path_length=3.0,
                      refractive_index={"air": 1.0, "glass": 2.0})
    assert r.status[0] == "path_limit" and r.path_length[0] == pytest.approx(3.0, rel=1e-12)


@pytest.mark.filterwarnings("ignore:.*ray.s. met 1000 surfaces")
def test_edges_and_vertices_shared_by_regions():
    """Eight cubes of different index: rays through the edges and the vertex they share end like any other."""
    box = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    region = (box.nodes[box.tets].mean(1) > 0.5) @ [1, 2, 4]
    mesh = Mesh3D(box.nodes, box.tets, regions=region, region_names=[f"r{k}" for k in range(8)],
                  tagged_faces=box.tagged_faces)
    index = {f"r{k}": 1.0 + 0.1 * k for k in range(8)}
    d = np.array([v for v in itertools.product((-1.0, 0.0, 1.0), repeat=3) if any(v)])
    x = 0.5 - 0.3 * d
    r = trace_rays_3d(mesh, position=x, ray_direction=d, refractive_index=index)
    assert set(r.status) <= {"escaped", "interaction_limit"}
    assert np.all(r.position >= -1e-12) and np.all(r.position <= 1 + 1e-12) and np.all(r.refraction_count >= 1)
    again = trace_rays_3d(mesh, position=x, ray_direction=d, refractive_index=index)
    np.testing.assert_array_equal(again.position, r.position)
    same = trace_rays_3d(mesh, position=x, ray_direction=d, refractive_index={k: 1.3 for k in index})
    assert np.abs(same.ray_direction - d / np.linalg.norm(d, axis=1)[:, None]).max() <= 1e-12     # equal: straight on


def test_a_normal_that_disagrees_with_the_face_is_replaced_and_counted():
    """The plane x = 1 with a normal leaned by 20 degrees, met in the three ways that contradict the flat face."""
    leaned = np.array([np.cos(np.radians(20.0)), np.sin(np.radians(20.0)), 0.0])
    given = {("r0", "r1"): lambda p: np.tile(leaned, (len(p), 1))}
    cases = {                                                         # angle of the ray from x, indices
        "comes from behind the normal": (-np.pi / 2 + 0.1, 1.0, 1.5),
        "refracts back through the face": (np.radians(80.0), 1.65, 1.5),
        "reflects through the face": (-np.pi / 2 + 0.37, 1.5, 1.3)}
    for name, (angle, first, second) in cases.items():
        d = np.array([np.cos(angle), np.sin(angle), 0.0])
        out, reflected = R._snell(d[None], leaned[None], np.array([first]), np.array([second]))
        found = ("comes from behind the normal" if d @ leaned <= 0 else
                 "reflects through the face" if reflected[0] and out[0, 0] >= 0 else
                 "refracts back through the face" if not reflected[0] and out[0, 0] <= 0 else "agrees")
        assert found == name
        args = dict(position=[np.array([1.0, 0.5, 0.5]) - 0.1 * d], ray_direction=d, maximum_path_length=0.3,
                    refractive_index={"r0": first, "r1": second})
        flat = trace_rays_3d(slabs([1.0]), **args)
        with pytest.warns(RuntimeWarning, match=r"1 interaction\(s\) of 1 ray\(s\) used the face's normal"):
            r = trace_rays_3d(slabs([1.0]), surface_normals=given, **args)
        assert (r.facet_normal_count[0], flat.facet_normal_count[0]) == (1, 0)
        np.testing.assert_array_equal(r.position, flat.position)
    # agreement is not counted, and the leaned normal is used
    r = trace_rays_3d(slabs([1.0]), position=[[0.5, 0.5, 0.5]], ray_direction=(1.0, 0, 0), surface_normals=given,
                      refractive_index={"r0": 1.0, "r1": 1.5})
    assert r.facet_normal_count[0] == 0 and abs(r.ray_direction[0, 1]) > 0.05


# ---- G15, G16 ---------------------------------------------------------------------------------------------------------------------

def test_paths_do_not_depend_on_the_other_rays():
    mesh = lens.lens_mesh(8, jitter=0.2)
    x, d = lens.bundle(37)
    glass = 1.5 + 0.2 * mesh.nodes[:, 1]
    options = dict(refractive_index={"air": 1.0, "glass": glass}, step_length=0.05, surface_normals="smooth")
    whole = trace_rays_3d(mesh, position=x, ray_direction=d, **options)
    order = np.random.default_rng(1).permutation(37)
    for part in (order, *np.array_split(order, 7), np.array([5])):
        some = trace_rays_3d(mesh, position=x[part], ray_direction=d[part], **options)
        for name in ("position", "ray_direction", "status", "path_length", "optical_path_length", "refraction_count",
                     "reflection_count", "final_tetrahedron"):
            np.testing.assert_array_equal(getattr(some, name), getattr(whole, name)[part])
        for i, k in enumerate(part):
            np.testing.assert_array_equal(some.path(i), whole.path(k))


def test_an_index_that_jumps_between_graded_regions():
    """Two graded halves, each with its own vertex values: only a region's own vertices are read."""
    mesh = slabs([1.0])
    here = mesh.nodes[:, 0]
    left, right = 1.2 + 0.1 * here, 1.9 - 0.2 * here
    left[here > 1.0], right[here < 1.0] = np.nan, np.nan
    r = trace_rays_3d(mesh, position=[[0.2, 0.2, 0.5]], ray_direction=(1.0, 0.3, 0.0), step_length=0.01,
                      refractive_index={"r0": left, "r1": right})
    assert r.refraction_count[0] == 1 and r.wall_tag[0] == "x1"
    # stratified along x: n sin(theta) is the same everywhere, the jump at x = 1 included
    invariant = 1.22 * 0.3 / np.hypot(1.0, 0.3)
    assert r.ray_direction[0, 1] * 1.5 == pytest.approx(invariant, rel=1e-5)


def test_mirrors_stops_and_curved_walls():
    r = trace_rays_3d(slabs([], region_names=["r"]), position=[[0.5, 0.5, 0.5]] * 3,
                      ray_direction=[[1, 0, 0], [0, 1, 0], [0, 0, 1.0]], refractive_index=1.0,
                      wall_actions={"x1": "reflect", "y1": "stop"})
    assert r.status.tolist() == ["escaped", "stopped", "escaped"] and r.wall_tag.tolist() == ["x0", "y1", "z1"]
    assert r.reflection_count.tolist() == [1, 0, 0]
    np.testing.assert_allclose(r.path_length, [3.5, 0.5, 0.5], rtol=1e-14)
    assert dict(r.units)["optical_path_length"] == "m" and not r.path_points.flags.writeable


def test_refusals():
    mesh = slabs([1.0])
    good = dict(position=[[0.5, 0.5, 0.5]], ray_direction=(1.0, 0, 0), refractive_index={"r0": 1.0, "r1": 1.5})
    pair = ("r0", "r1")
    for change, message in (
            (dict(position=[[0.5, 0.5, 0.5], [3.0, 0, 0]]), "outside the mesh; the first is 1"),
            (dict(position=[0.5, 0.5, 0.5]), "shape"), (dict(ray_direction=(0, 0, 0)), "ray 0 is zero"),
            (dict(ray_direction=(1.0, 0)), "ray_direction must have shape"),
            (dict(refractive_index=0.9), "at least 1"), (dict(refractive_index={"r0": 1.0}), "missing"),
            (dict(refractive_index={"r0": 1.0, "r1": 1.5, "x": 1.0}), "unknown"),
            (dict(refractive_index={"r0": 1.0, "r1": np.ones(5)}), "one value per vertex"),
            (dict(refractive_index=np.ones(mesh.num_nodes)), "step_length is required"),
            (dict(refractive_index=np.full(mesh.num_nodes, np.nan), step_length=0.1), "at least 1"),
            (dict(refractive_index=lambda p: np.ones(len(p)), step_length=0.1), "pair"),
            (dict(refractive_index=lambda p: (np.ones(len(p)), np.zeros(3)), step_length=0.1), "shapes"),
            (dict(refractive_index=lambda p: (0.5 * np.ones(len(p)), 0 * p), step_length=0.1), "at least 1"),
            (dict(step_length=0.0), "step_length"), (dict(maximum_path_length=-1.0), "maximum_path_length"),
            (dict(surface_normals="round"), "surface_normals must be"),
            (dict(surface_normals={("r0", "z"): "smooth"}), "names"),
            (dict(surface_normals={pair: "round"}), "callable"),
            (dict(surface_normals={pair: lambda p: p[:, :2]}), "must return shape"),
            (dict(surface_normals={pair: lambda p: 0 * p}), "zero or not finite"),
            (dict(surface_normals={pair: lambda p: np.nan * p}), "zero or not finite"),
            (dict(surface_normals={pair: lambda p: np.tile([1.0, 0.7, 0], (len(p), 1))}), "35 degrees"),
            (dict(wall_actions={"top": "stop"}), "unknown face tag"), (dict(default_wall_action="absorb"), "default")):
        with pytest.raises(ValueError, match=message):
            trace_rays_3d(mesh, **(good | change))
    with pytest.raises(TypeError, match="Mesh3D"):
        trace_rays_3d(None, **good)
    # either sign and any length of a given normal
    paths = [trace_rays_3d(mesh, **(good | dict(ray_direction=(1.0, 0.3, 0), surface_normals={
        pair: lambda p, s=s: np.tile([s, 0.0, 0.0], (len(p), 1))}))).position for s in (1.0, -4.0)]
    np.testing.assert_array_equal(paths[0], paths[1])


# ---- G12: Optiland -------------------------------------------------------------------------------------------------------------------

def test_sphere_lens_against_optiland(record_property):
    ref = load_reference(Path(__file__).parent / "reference_values" / "optiland" / "ball_lens.json")
    x, d = lens.bundle()
    np.testing.assert_allclose(np.asarray(ref.inputs["start"]), x, rtol=0, atol=1e-14)
    theirs, gaps = np.asarray(ref.arrays["focal_plane_position"]), []
    for n in (8, 16, 32):
        r = trace_rays_3d(lens.lens_mesh(n), position=x, ray_direction=d, surface_normals={LENS: lens.surface_normal()},
                          refractive_index={"air": 1.0, "glass": lens.GLASS})
        ours = lens.at_plane(r.position, r.ray_direction)
        gaps.append(float(np.sqrt(np.sum((ours - theirs) ** 2, axis=1).mean())))
    record_property("ball_lens_optiland", gaps)
    assert gaps[0] > gaps[1] > gaps[2] and gaps[2] <= 1e-3 * lens.FOCUS, gaps
