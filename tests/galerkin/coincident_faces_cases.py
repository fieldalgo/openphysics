"""Two copper bars end to end across a box, joined with shared nodes, split (own nodes on the joint) or apart.

The box is [0, 0.3] x [0, 0.1] x [0, 0.1] m, Kuhn tetrahedra of 1 cm; "bar1" fills 0.05 < x < 0.15 and "bar2"
0.15 < x < 0.25, both over 0.03 < y, z < 0.07; "air" the rest. Flux walls on all six faces carry a uniform
field B0 z_hat (A = B0 z_hat x (r - c) / 2 about the box's centre c).
"""
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh

H = 0.01
LX, LY, LZ = 0.3, 0.1, 0.1
JOINT = 0.15
Y0, Y1 = 0.03, 0.07
SIGMA_CU = 5.8e7
WALLS = ("x0", "x1", "y0", "y1", "z0", "z1")
REGIONS = ["air", "bar1", "bar2"]


def _tagged(nodes, tets):
    """Outward faces on the six box planes, tagged by plane; faces inside the box stay untagged."""
    probe = Mesh3D(nodes, tets)
    faces = probe.outward_boundary_faces()
    centre = nodes[faces].mean(axis=1)
    tol = 1e-9 * LX
    planes = {"x0": (0, 0.0), "x1": (0, LX), "y0": (1, 0.0), "y1": (1, LY), "z0": (2, 0.0), "z1": (2, LZ)}
    return {name: faces[np.abs(centre[:, axis] - value) < tol] for name, (axis, value) in planes.items()}


def bars(kind="merged", gap=1e-6, offset=0.0, keep=None):
    """Mesh3D of the two bars. kind: "merged" (joint nodes shared), "split" (bar2's joint nodes duplicated;
    ``offset`` moves the duplicates by that distance along x; ``keep="perimeter"`` keeps the joint's perimeter
    nodes shared) or "gap" (an air layer ``gap`` thick between the bars)."""
    xs = list(np.linspace(0.0, LX, round(LX / H) + 1))
    j = round(JOINT / H)
    if kind == "gap":
        xs = xs[:j + 1] + [JOINT + gap] + [x + gap for x in xs[j + 1:]]
        xs[-1] = LX + gap
    xs = np.asarray(xs)
    base = box_mesh(1.0, 1.0, 1.0, len(xs) - 1, round(LY / H), round(LZ / H))
    nodes = base.nodes.copy()
    ix = np.rint(nodes[:, 0] * (len(xs) - 1)).astype(int)
    nodes[:, 0] = xs[ix]
    nodes[:, 1] *= LY
    nodes[:, 2] *= LZ
    tets = base.tets.copy()
    cx = nodes[tets].mean(axis=1)[:, 0]
    lo2 = JOINT + (gap if kind == "gap" else 0.0)
    cy, cz = nodes[tets].mean(axis=1)[:, 1], nodes[tets].mean(axis=1)[:, 2]
    inside = (cy > Y0) & (cy < Y1) & (cz > Y0) & (cz < Y1)
    region = np.zeros(len(tets), dtype=int)
    region[inside & (cx > 0.05) & (cx < JOINT)] = 1
    region[inside & (cx > lo2) & (cx < 0.25 + (gap if kind == "gap" else 0.0))] = 2
    if kind == "split":
        y, z = nodes[:, 1], nodes[:, 2]
        e = 1e-12
        joint = np.flatnonzero((np.abs(nodes[:, 0] - JOINT) < e) & (y > Y0 - e) & (y < Y1 + e) & (z > Y0 - e)
                               & (z < Y1 + e))
        if keep == "perimeter":
            on = lambda v: (np.abs(v - Y0) < e) | (np.abs(v - Y1) < e)
            joint = joint[~(on(y[joint]) | on(z[joint]))]
        twin = np.arange(len(nodes), len(nodes) + len(joint))
        new_id = np.arange(len(nodes))
        new_id[joint] = twin
        extra = nodes[joint].copy()
        extra[:, 0] += offset
        nodes = np.vstack([nodes, extra])
        own = region == 2
        tets[own] = new_id[tets[own]]
    elif kind not in ("merged", "gap"):
        raise ValueError(kind)
    return Mesh3D(nodes, tets, regions=region, region_names=REGIONS, tagged_faces=_tagged(nodes, tets))


def split_count():
    """Coincident faces of the split mesh: both sides of the joint's 32 triangles (bar1 | bar2) and of bar2's
    32 lateral triangles in the cell layer at the joint (air | bar2)."""
    side = round((Y1 - Y0) / H)
    return {("bar1", "bar2"): 2 * 2 * side * side, ("air", "bar2"): 2 * 4 * side * 2}


def applied(b0=1e-3):
    centre = np.array([LX / 2, LY / 2, LZ / 2])

    def potential(points, *t):
        r = np.asarray(points) - centre
        a = np.zeros(r.shape)
        a[:, 0] = -0.5 * b0 * r[:, 1]
        a[:, 1] = 0.5 * b0 * r[:, 0]
        return a
    return potential


def conductivity(mesh):
    return np.where(mesh.regions > 0, SIGMA_CU, 0.0)


def stacked(split=True):
    """bar1 (0.03 < z < 0.05) under bar2 (0.05 < z < 0.07), both over 0.03 < y < 0.07 and the whole length in x
    (so bar2 can translate along x); split: bar2's nodes on z = 0.05 duplicated."""
    base = box_mesh(LX, LY, LZ, round(LX / H), round(LY / H), round(LZ / H))
    nodes, tets = base.nodes.copy(), base.tets.copy()
    c = nodes[tets].mean(axis=1)
    inside = (c[:, 1] > Y0) & (c[:, 1] < Y1)
    region = np.zeros(len(tets), dtype=int)
    region[inside & (c[:, 2] > 0.03) & (c[:, 2] < 0.05)] = 1
    region[inside & (c[:, 2] > 0.05) & (c[:, 2] < 0.07)] = 2
    if split:
        e = 1e-12
        y = nodes[:, 1]
        joint = np.flatnonzero((np.abs(nodes[:, 2] - 0.05) < e) & (y > Y0 - e) & (y < Y1 + e))
        new_id = np.arange(len(nodes))
        new_id[joint] = np.arange(len(nodes), len(nodes) + len(joint))
        nodes = np.vstack([nodes, nodes[joint]])
        own = region == 2
        tets[own] = new_id[tets[own]]
    return Mesh3D(nodes, tets, regions=region, region_names=REGIONS, tagged_faces=_tagged(nodes, tets))


def sheet_coil(mesh):
    """A stranded coil: 1 A along y through the air layer z < 0.01 (from wall y0 to wall y1), per tetrahedron."""
    c = mesh.nodes[mesh.tets].mean(axis=1)
    density = np.zeros((mesh.num_tets, 3))
    density[c[:, 2] < H, 1] = 1.0 / (LX * H)
    return density
