# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Discrete operators of grey radiation in a planar 2D medium (package-private).

``Diffusion`` holds the P1 matrices on the mesh's nodes: conduction-like stiffness 1/(3 beta), absorption
mass and Marshak walls. ``Transport`` holds the discrete-ordinates operator: linear discontinuous elements
with upwind edge fluxes, one sparse factorization per direction; directions that a symmetry line exchanges
are factorized together. Corner values are numbered 3*triangle + local node. Consistent SI units.

A wall sends back emissivity E_w/pi + (1 - emissivity) G_w/D, with D the directions' own half-range sum
of w s.n and G_w the irradiation, so an isothermal enclosure is an exact solution and every edge conserves
energy. The emitted flux is then emissivity D E_w/pi, which tends to emissivity E_w with the directions.
"""
import numpy as np
from scipy.sparse import block_array, coo_array, csc_array, diags_array
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from .core.triangles import edge_table

__all__ = ["Diffusion", "DiffusionPreconditioner", "GmresError", "Mesh2", "Transport", "gmres",
           "isolated_cells"]

_EDGE = np.array([[2.0, 1.0], [1.0, 2.0]])/6
_CELL = (np.ones((3, 3))+np.eye(3))/12
#: scattered intensity per incident radiation, and the diffusion coefficient times beta
ISOTROPIC = 1/(4*np.pi)
DIFFUSION = 1/3
#: intensity emitted per volume and black emissive power, over the absorption coefficient
BLACK = 1/np.pi


class GmresError(RuntimeError):
    """The iterative solve of the transfer equation did not reach its tolerance; ``residual`` is relative."""

    def __init__(self, reason, residual):
        super().__init__(reason)
        self.residual = float(residual)


def gmres(apply, b, precondition, *, tolerance, restart=60, max_iterations=600):
    """Right-preconditioned restarted GMRES from zero: (x, iterations), accepted on the true residual."""
    norm = float(np.linalg.norm(b))
    x = np.zeros_like(b)
    if norm == 0:
        return x, 0
    count, r, last = 0, b.copy(), np.inf
    while True:
        beta = float(np.linalg.norm(r))
        if not np.isfinite(beta):
            raise GmresError("nonfinite residual in the transfer solve", np.inf)
        if beta <= tolerance*norm:
            return x, count
        if count >= max_iterations or beta > 0.5*last:
            raise GmresError(f"the transfer solve stopped at relative residual {beta/norm:.2e} after {count} GMRES "
                             f"iterations (tolerance {tolerance:.0e})", beta/norm)
        last = beta
        v, z, h = [r/beta], [], np.zeros((restart+1, restart))
        g = np.zeros(restart+1)
        g[0] = beta
        turns = []
        for j in range(restart):
            z.append(precondition(v[j]))
            w = apply(z[j])
            count += 1
            for _ in range(2):                      # twice is enough: orthogonal to rounding
                for i, vi in enumerate(v):
                    c = float(vi@w)
                    h[i, j] += c
                    w = w-c*vi
            h[j+1, j] = following = float(np.linalg.norm(w))
            for i, (c, s) in enumerate(turns):
                h[i, j], h[i+1, j] = c*h[i, j]+s*h[i+1, j], -s*h[i, j]+c*h[i+1, j]
            size = float(np.hypot(h[j, j], h[j+1, j]))
            if size == 0:
                raise GmresError("the transfer system is singular", beta/norm)
            c, s = h[j, j]/size, h[j+1, j]/size
            turns.append((c, s))
            h[j, j], h[j+1, j] = size, 0.0
            g[j], g[j+1] = c*g[j], -s*g[j]
            if abs(g[j+1]) <= 0.5*tolerance*norm or following == 0 or count >= max_iterations:
                break
            v.append(w/following)
        n = len(z)
        y = np.linalg.solve(np.triu(h[:n, :n]), g[:n])
        x = x+sum(yi*zi for yi, zi in zip(y, z))
        r = b-apply(x)


class Mesh2:
    """Element data shared by both methods; ``corner`` (3M,) is each corner's node."""

    def __init__(self, p, t, area, boundary):
        self.p, self.t, self.area, self.boundary = p, np.asarray(t), area, boundary
        self.n, self.m = len(p), len(t)
        self.corner = self.t.ravel()
        x = p[self.t]
        opposite = np.roll(x, -2, axis=1)-np.roll(x, -1, axis=1)
        self.gradient = np.stack([-opposite[..., 1], opposite[..., 0]], axis=2)/(2*area[:, None, None])
        w = boundary.walls
        self.wall_edges, self.emissivity = boundary.edges[:w], boundary.emissivity
        self.wall_length, self.wall_owner = boundary.length[:w], boundary.triangle[:w]

    def cells(self, density):
        """(N, N) CSR mass matrix of a (M,) density."""
        return self.cell_matrix((density*self.area)[:, None, None]*_CELL)

    def stiffness(self, density):
        return self.cell_matrix((density*self.area)[:, None, None]
                           * np.einsum("eid,ejd->eij", self.gradient, self.gradient))

    def cell_matrix(self, local):
        """(N, N) CSR sum of (M, 3, 3) element matrices."""
        rows, cols = np.repeat(self.t, 3, axis=1).ravel(), np.tile(self.t, (1, 3)).ravel()
        return coo_array((local.ravel(), (rows, cols)), shape=(self.n, self.n)).tocsr()

    def walls(self, density):
        """(N, N) CSR edge mass matrix of a (walls,) density."""
        local = (density*self.wall_length)[:, None, None]*_EDGE
        rows, cols = np.repeat(self.wall_edges, 2, axis=1).ravel(), np.tile(self.wall_edges, (1, 2)).ravel()
        return coo_array((local.ravel(), (rows, cols)), shape=(self.n, self.n)).tocsr()

    def corner_load(self, density, corners):
        """(N,) integral of density times the field with (3M,) corner values, against the node shapes."""
        local = (density*self.area)[:, None]*(corners.reshape(-1, 3)@_CELL)
        return np.bincount(self.corner, local.ravel(), minlength=self.n)

    def wall_load(self, density, ends):
        """(N,) integral over the walls of density times the field with (walls, 2) end values."""
        local = (density*self.wall_length)[:, None]*(ends@_EDGE)
        return np.bincount(self.wall_edges.ravel(), local.ravel(), minlength=self.n)

    def nodal(self, corners):
        """(N,) area-weighted mean of the corner values that meet at each node."""
        weight = np.repeat(self.area, 3)
        return (np.bincount(self.corner, weight*corners, minlength=self.n)
                / np.bincount(self.corner, weight, minlength=self.n))


class Diffusion:
    """P1 matrices for absorption ``kappa`` and extinction ``beta``, both (M,) in 1/m."""

    def __init__(self, mesh, kappa, beta):
        eps = mesh.emissivity
        #: Marshak: q.n = eps/(2 (2 - eps)) (G - 4 E_w)
        self.coefficient = eps/(2*(2-eps))
        self.absorption = mesh.cells(kappa)
        self.walls = mesh.walls(self.coefficient)
        self.stiffness = mesh.stiffness(DIFFUSION/beta)
        self.matrix = self.stiffness+self.absorption+self.walls


class Transport:
    """``sweep(source, incoming)`` solves every direction for a given isotropic source and wall intensity."""

    def __init__(self, mesh, beta, quadrature):
        self.mesh, self.quadrature = mesh, quadrature
        b, m = mesh.boundary, mesh.m
        self.s, self.w = quadrature.directions[:, :2], quadrature.weights
        self.half_range = quadrature.half_range(b.normal[:b.walls])
        cells = np.arange(3*m).reshape(m, 3)
        self._mass = (beta*mesh.area)[:, None, None]*_CELL
        self._rows, self._cols = np.repeat(cells, 3, axis=1).ravel(), np.tile(cells, (1, 3)).ravel()
        # edge f = 3*triangle + local edge joins local nodes i and i + 1 (counter-clockwise triangles)
        self._ends = np.stack([cells, np.roll(cells, -1, axis=1)], axis=2).reshape(-1, 2)
        x = mesh.p[mesh.corner]
        along = x[self._ends[:, 1]]-x[self._ends[:, 0]]
        self._normal = np.column_stack([along[:, 1], -along[:, 0]])       # length times the outward normal
        _, counts, slots = edge_table(mesh.t, mesh.n)
        start = np.concatenate(([0], np.cumsum(counts)[:-1]))
        pair = start[counts == 2]
        one, two = slots[pair], slots[pair+1]
        self._inner = np.concatenate([one, two])
        self._beyond = self._ends[np.concatenate([two, one])][:, ::-1]    # the neighbour runs the other way
        lookup = {tuple(sorted(mesh.corner[self._ends[f]].tolist())): int(f) for f in slots[start[counts == 1]]}
        outer = np.array([lookup[(int(a), int(c))] for a, c in b.edges], dtype=int)
        self._mirror = outer[b.walls:]
        ends = self._ends[outer[:b.walls]]
        swap = mesh.corner[ends[:, 0]] != mesh.wall_edges[:, 0]
        ends[swap] = ends[swap][:, ::-1]
        self.wall_ends = ends                                             # corners in the order of wall_edges
        self._through = self._normal[outer[:b.walls]]@self.s.T            # (walls, D) length times s.n
        self._factorize()

    def _factorize(self):
        axes = np.unique(self.mesh.boundary.mirror_axis)
        images = {axis: self.quadrature.mirrored(axis) for axis in axes}
        left, self.groups, shared = np.ones(len(self.w), dtype=bool), [], {}
        for d in range(len(self.w)):
            if not left[d]:
                continue
            group = [d]
            for axis in axes:
                group += [int(images[axis][g]) for g in group if int(images[axis][g]) not in group]
            left[group] = False
            if len(group) > 1:
                self.groups.append((np.array(group), None, splu(self._matrix(group, images))))
                continue
            # triangles in the order the direction passes them: block lower triangular, so no fill; the
            # diagonal blocks have a positive definite symmetric part and need no pivoting. Directions of one
            # azimuth differ by the length of s in the plane only: same order, matrix linear in that length.
            azimuth, length = d % self.quadrature.azimuthal, float(np.hypot(*self.s[d]))
            if azimuth not in shared:
                order = (3*self._order(d)[:, None]+np.arange(3)).ravel()
                fixed, whole = (self._matrix(group, images, streaming=part)[order][:, order] for part in (0.0, 1.0))
                for part in (fixed, whole):
                    part.sort_indices()                        # splu would sort the shared indices in place
                shared[azimuth] = order, fixed.data, (whole.data-fixed.data)/length, whole
            order, fixed, streaming, pattern = shared[azimuth]
            matrix = csc_array((fixed+length*streaming, pattern.indices, pattern.indptr), shape=pattern.shape)
            self.groups.append((np.array(group), order,
                                splu(matrix, permc_spec="NATURAL", diag_pivot_thresh=0.0)))

    def _order(self, d):
        """(M,) triangles sorted so that each comes after every triangle upstream of it."""
        enters = self._entering(self._normal[self._inner]@self.s[d])
        here, upstream = self._inner[enters]//3, self._beyond[enters][:, 0]//3
        level = np.zeros(self.mesh.m, dtype=int)
        for _ in range(self.mesh.m):
            following = np.zeros_like(level)
            np.maximum.at(following, here, level[upstream]+1)
            if np.array_equal(following, level):
                return np.argsort(level, kind="stable")
            level = following
        raise ValueError("the triangles have no order along a direction; the mesh overlaps itself")

    def _matrix(self, group, images, streaming=1.0):
        """CSC matrix of the directions in ``group``; ``streaming`` scales every term with s (zeros are kept)."""
        size, rows, cols, values = 3*self.mesh.m, [], [], []

        def add(row, col, local):
            rows.append(np.repeat(row, col.shape[1], axis=1).ravel())
            cols.append(np.tile(col, (1, row.shape[1])).ravel())
            values.append(local.ravel())

        place = {d: k*size for k, d in enumerate(group)}
        for d, shift in place.items():
            s = streaming*self.s[d]
            volume = self._mass-(self.mesh.area/3)[:, None, None]*(self.mesh.gradient@s)[:, :, None]
            rows.append(self._rows+shift)
            cols.append(self._cols+shift)
            values.append(np.broadcast_to(volume, (self.mesh.m, 3, 3)).ravel())
            through = self._normal@s
            sense = self._normal@self.s[d]
            out = sense > 0
            out[self._inner] = ~self._entering(sense[self._inner])
            add(self._ends[out]+shift, self._ends[out]+shift, through[out][:, None, None]*_EDGE)
            enters = self._entering(sense[self._inner])
            add(self._ends[self._inner[enters]]+shift, self._beyond[enters]+shift,
                through[self._inner[enters]][:, None, None]*_EDGE)
            for axis, image in images.items():
                line = self._mirror[self.mesh.boundary.mirror_axis == axis]
                line = line[sense[line] < 0]
                add(self._ends[line]+shift, self._ends[line]+place[int(image[d])],
                    through[line][:, None, None]*_EDGE)
        n = size*len(group)
        return coo_array((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsc()

    @staticmethod
    def _entering(through):
        """Interior edges whose upwind trace is the neighbour's."""
        return through < 0

    def sweep(self, source, incoming, *, streaming=None, vectors=False):
        """(G (3M,), G_w (walls, 2)[, q (3M, 2)]) for (3M,) ``source`` and (walls, 2) ``incoming`` in W/(m^2 sr).

        ``streaming`` (M, 2) adds the source -s.streaming, that of the deviation from an isotropic field with
        that gradient.
        """
        mesh = self.mesh
        volume = (mesh.area[:, None]*(source.reshape(-1, 3)@_CELL)).ravel()
        edge = incoming@_EDGE
        incident, flux = np.zeros(3*mesh.m), np.zeros((3*mesh.m, 2))
        irradiation = np.zeros((len(self.wall_ends), 2))
        ends, count = self.wall_ends.ravel(), 3*mesh.m
        outward = self._through/mesh.wall_length[:, None]
        for group, order, factor in self.groups:
            rhs = np.tile(volume, len(group))
            for k, d in enumerate(group):
                if streaming is not None:
                    rhs[k*count:(k+1)*count] -= np.repeat(mesh.area/3*(streaming@self.s[d]), 3)
                load = np.maximum(-self._through[:, d], 0.0)[:, None]*edge
                rhs[k*count:(k+1)*count] += np.bincount(ends, load.ravel(), minlength=count)
            if order is None:
                values = factor.solve(rhs).reshape(len(group), count)
            else:
                values = np.empty((1, count))
                values[0, order] = factor.solve(rhs[order])
            incident += self.w[group]@values
            for k, d in enumerate(group):
                irradiation += (self.w[d]*np.maximum(outward[:, d], 0.0))[:, None]*values[k][self.wall_ends]
                if vectors:
                    flux += (self.w[d]*values[k])[:, None]*self.s[d]
        return (incident, irradiation, flux) if vectors else (incident, irradiation)

    def reflected(self, irradiation):
        """(walls, 2) intensity that the walls send back of the (walls, 2) irradiation."""
        return ((1-self.mesh.emissivity)/self.half_range)[:, None]*irradiation

    def emitted(self, ends):
        """(walls, 2) intensity emitted by walls with the (walls, 2) black emissive powers."""
        return (self.mesh.emissivity/np.pi)[:, None]*ends


class DiffusionPreconditioner:
    """r -> r + g, g the P1 response to the radiation that r scatters and reflects.

    ``scattering`` (M,) is the part of the extinction that returns radiation; ``slope`` (N,) = dE/dT and
    ``thermal`` (the factorizable (N, N) temperature matrix, with its free nodes) add conduction.
    """

    def __init__(self, mesh, kappa, scattering, *, slope=None, thermal=None, free=None):
        self.mesh, self.kappa, self.scattering = mesh, kappa, scattering
        beta = kappa+scattering
        path = 4*float(mesh.area.sum())/float(mesh.boundary.length.sum())
        beta = np.maximum(beta, 1/(4*path))                    # a transparent cell has no diffusion coefficient
        diffusion = Diffusion(mesh, kappa, beta)
        matrix = diffusion.matrix
        silent = isolated_cells(mesh, kappa)
        if np.any(silent):                                     # no loss there: the P1 matrix alone is singular
            matrix = matrix+mesh.cells(np.where(silent, beta, 0.0))
        eps = mesh.emissivity
        self.back, self.pass_on = (1-eps)/(2-eps), 1/(2*(2-eps))
        self.free, self.coupled = free, thermal is not None
        n = mesh.n
        if self.coupled:
            exchange = diffusion.absorption[free]
            up = -(4*diffusion.absorption+4*diffusion.walls)@diags_array(slope)
            system = block_array([[thermal[free][:, free], -exchange], [up[:, free], matrix]])
            self.factor, self.size = splu(system.tocsc()), len(free)
        else:
            self.factor, self.size = splu(matrix.tocsc()), 0
        self.n = n

    def __call__(self, r):
        mesh = self.mesh
        volume, wall = r[:3*mesh.m], r[3*mesh.m:].reshape(-1, 2)
        rhs = mesh.corner_load(self.scattering, volume)+mesh.wall_load(2*self.back, wall)
        if self.coupled:
            heat = mesh.corner_load(self.kappa, volume)+mesh.wall_load(mesh.emissivity, wall)
            rhs = np.concatenate([heat[self.free], rhs])
        g = self.factor.solve(rhs)[self.size:]
        out = r.copy()
        out[:3*mesh.m] += g[mesh.corner]
        out[3*mesh.m:] += (self.pass_on[:, None]*g[mesh.wall_edges]-self.back[:, None]*wall).ravel()
        return out


def isolated_cells(mesh, kappa):
    """(M,) whether nothing emits or absorbs in the triangle's connected part of the medium."""
    graph = coo_array((np.ones(3*mesh.m), (mesh.corner, np.roll(mesh.t, 1, axis=1).ravel())), shape=(mesh.n, mesh.n))
    count, label = connected_components(graph, directed=False)
    active = np.zeros(count, dtype=bool)
    active[label[mesh.t[kappa > 0, 0]]] = True
    active[label[mesh.wall_edges[mesh.emissivity > 0, 0]]] = True
    return ~active[label[mesh.t[:, 0]]]
