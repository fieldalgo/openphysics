# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D plane-strain linear static piezoelectricity on P1 or P2 triangles.

Solves, per metre of depth, the coupled equilibrium and Gauss law

    -div sigma = f,     div D = rho,
    sigma = c^E S - e^T E,     D = e S + eps^S E,     E = -grad phi,

for the displacement u (m) and the electric potential phi (V), in the e-form with Voigt order
1 = xx, 2 = yy, 3 = zz, 4 = yz, 5 = xz, 6 = xy of the material axes. The plane (x, y) of the mesh
is the material (1, 3) plane (axis 3 is the poling axis when the constants say so) and material
axis 2 is out of plane, with S2 = S4 = S6 = 0 and E2 = 0 (plane strain). The in-plane
engineering strain (S_xx, S_yy, gamma_xy) is (S1, S3, S5) and the field (E_x, E_y) is (E1, E3).
A material whose in-plane and antiplane parts are coupled (c^E between {1, 3, 5} and {4, 6}, or
e between rows {1, 3} and columns {4, 6}) is refused: its antiplane stresses would not be in
equilibrium. The out-of-plane normal stress sigma2 is reported as ``stress_zz``.

Displacement and potential use the same Lagrange order (1 or 2; the quadratic space and the
6x6 product quadrature are those of galerkin's quadratic electrostatics). Electrodes hold a
prescribed voltage or float (one shared unknown potential, zero total charge). The symmetric
indefinite system ``[[K, G], [G^T, -M]]`` is solved by sparse LU with two iterative-refinement
steps. NumPy only. See docs/packages/galerkin/piezoelectric.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.constants import epsilon_0
from scipy.sparse.linalg import splu

from . import _electrostatics_p2 as _p2
from .core.backend import is_live
from .core.checks import readonly_copy
from .core.materials import is_per_region, region_index
from .core.triangles import triangle_geometry
from .mesh import Mesh
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["PiezoelectricResult", "solve_piezoelectric"]

_EDGE_POINTS, _EDGE_WEIGHTS = np.polynomial.legendre.leggauss(5)
_EDGE_POINTS, _EDGE_WEIGHTS = (_EDGE_POINTS + 1) / 2, _EDGE_WEIGHTS / 2
_IN_PLANE = [0, 2, 4]           # Voigt 1, 3, 5: S_xx, S_yy, gamma_xy
_ANTIPLANE = [3, 5]             # Voigt 4, 6
_FIELD = [0, 2]                 # material axes 1, 3: E_x, E_y
_ORDERING = "COLAMD"            # SuperLU column ordering
_REFINEMENT_STEPS = 2           # iterative-refinement steps after the LU solve


@dataclass(frozen=True)
class PiezoelectricResult(ResultSurface):
    """A plane-strain piezoelectric solution, per metre of depth.

    displacement (D, 2) m and electric_potential (D,) V at the degrees of freedom: the mesh
    nodes, then (element_order=2) the midpoints of ``edges`` (E, 2). Element fields, constant on
    P1 triangles and taken at the centroid on P2 ones: strain (T, 3) (S_xx, S_yy, gamma_xy),
    stress (T, 3) Pa (sigma_xx, sigma_yy, sigma_xy), stress_zz (T,) Pa (out of plane),
    electric_field (T, 2) V/m and electric_flux_density (T, 2) C/m^2. charge_per_depth
    {electrode: C/m}, the free charge on each electrode (zero on a floating one up to
    round-off); electrode_potential {electrode: V}. reaction_force_per_depth (D, 2) N/m at the
    prescribed displacement components (zero elsewhere). stored_energy_per_depth
    ``1/2 int (sigma:S + D.E)`` in J/m. Arrays are read-only.
    """
    mesh: Mesh
    displacement: np.ndarray
    electric_potential: np.ndarray
    edges: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    stress_zz: np.ndarray
    electric_field: np.ndarray
    electric_flux_density: np.ndarray
    charge_per_depth: dict
    electrode_potential: dict
    reaction_force_per_depth: np.ndarray
    stored_energy_per_depth: float

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "charges, forces and energies"
    UNITS = MappingProxyType({
        "displacement": "m", "electric_potential": "V", "strain": "1", "stress": "Pa", "stress_zz": "Pa",
        "electric_field": "V/m", "electric_flux_density": "C/m^2", "charge_per_depth": "C/m",
        "electrode_potential": "V", "reaction_force_per_depth": "N/m", "stored_energy_per_depth": "J/m"})


# -- inputs -----------------------------------------------------------------------------------

def _real_array(value, name):
    if is_live(value):
        raise TypeError(f"{name}: galerkin.piezoelectric takes NumPy values only")
    array = np.asarray(value)
    if array.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be real")
    array = array.astype(float)
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must be finite")
    return array


def _tensor(mesh, value, shape, name):
    """(M, *shape) per region and (T,) region ids, for a constant or a region table."""
    def one(v, where):
        a = _real_array(v, f"{name}{where}")
        if shape == (3, 3) and a.ndim == 0:
            a = a * np.eye(3)
        if a.shape != shape:
            raise ValueError(f"{name}{where} must have shape {shape} (Voigt), got {a.shape}")
        return a
    if not is_per_region(value):
        return one(value, "")[None], np.zeros(len(mesh.triangles), dtype=int)
    regions, names = region_index(mesh)
    unknown, missing = [k for k in value if k not in names], [n for n in names if n not in value]
    if unknown or missing:
        raise ValueError(f"{name} regions must match mesh.region_names exactly; missing {missing}, unknown {unknown}")
    return np.stack([one(value[n], f" in region {n!r}") for n in names]), np.asarray(regions, dtype=int)


def _materials(mesh, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity):
    c, rc = _tensor(mesh, elasticity_tensor, (6, 6), "elasticity_tensor")
    e, re = _tensor(mesh, piezoelectric_stress_coefficient, (3, 6), "piezoelectric_stress_coefficient")
    k, rk = _tensor(mesh, relative_permittivity, (3, 3), "relative_permittivity")
    for i in range(len(c)):
        where = "" if len(c) == 1 else f" (region {i})"
        scale = np.max(np.abs(c[i]))
        if not np.all(np.abs(c[i] - c[i].T) <= 1e-12 * scale):
            raise ValueError(f"elasticity_tensor{where} must be symmetric")
        if np.any(np.abs(c[i][np.ix_(_IN_PLANE, _ANTIPLANE)]) > 1e-12 * scale):
            raise ValueError(f"elasticity_tensor{where} couples the in-plane (1, 3, 5) and antiplane (4, 6) Voigt "
                             "components: plane strain in the material (1, 3) plane does not close")
        if np.min(np.linalg.eigvalsh(c[i][np.ix_(_IN_PLANE, _IN_PLANE)])) <= 0:
            raise ValueError(f"elasticity_tensor{where} must be positive definite on (S1, S3, S5)")
    for i in range(len(e)):
        where = "" if len(e) == 1 else f" (region {i})"
        scale = np.max(np.abs(e[i]))
        if scale > 0 and np.any(np.abs(e[i][np.ix_(_FIELD, _ANTIPLANE)]) > 1e-12 * scale):
            raise ValueError(f"piezoelectric_stress_coefficient{where} couples E1 or E3 to the antiplane strains "
                             "(4, 6): plane strain in the material (1, 3) plane does not close")
    for i in range(len(k)):
        where = "" if len(k) == 1 else f" (region {i})"
        scale = np.max(np.abs(k[i]))
        if not np.all(np.abs(k[i] - k[i].T) <= 1e-12 * scale):
            raise ValueError(f"relative_permittivity{where} must be symmetric")
        if np.min(np.linalg.eigvalsh(k[i][np.ix_(_FIELD, _FIELD)])) <= 0:
            raise ValueError(f"relative_permittivity{where} must be positive definite on (1, 3)")
    c2 = c[:, _IN_PLANE][:, :, _IN_PLANE][rc]                       # (T, 3, 3)
    e2 = e[:, _FIELD][:, :, _IN_PLANE][re]                          # (T, 2, 3)
    eps2 = epsilon_0 * k[:, _FIELD][:, :, _FIELD][rk]               # (T, 2, 2)
    cz = c[:, 1, _IN_PLANE][rc]                                     # (T, 3): c21, c23, c25
    ez = e[:, _FIELD, 1][re]                                        # (T, 2): e12, e32
    return c2, e2, eps2, cz, ez


def _scalar_field(value, x, y, name):
    raw = value(x, y) if callable(value) else value
    array = _real_array(raw, name)
    return np.broadcast_to(array, np.shape(x)).astype(float)


def _vector_field(value, x, y, name):
    raw = value(x, y) if callable(value) else value
    array = _real_array(raw, name)
    return np.broadcast_to(array, np.shape(x) + (2,)).astype(float)


# -- the problem ------------------------------------------------------------------------------

class _Piezo:
    def __init__(self, mesh, order, materials, electrodes, prescribed, potential, traction, surface_charge, force,
                 charge):
        if not isinstance(mesh, Mesh):
            raise ValueError("mesh must be a galerkin.mesh.Mesh")
        if isinstance(order, bool) or order not in (1, 2):
            raise ValueError("element_order must be 1 (linear) or 2 (quadratic), the same for displacement and "
                             "potential")
        p, t, _area, _boundary, components, _labels = triangle_geometry(mesh)
        if components != 1:
            raise ValueError("the mesh must be connected")
        self.mesh, self.order, self.nodes, self.t = mesh, order, p, np.asarray(mesh.triangles)
        self.c2, self.e2, self.eps2, self.cz, self.ez = materials
        if order == 2:
            self.space = _p2.space(mesh)
            self.n, self.cells, self.edges = self.space.size, self.space.cells, self.space.edges
            mids = 0.5 * (p[self.edges[:, 0]] + p[self.edges[:, 1]])
            self.coords = np.concatenate([p, mids])
        else:
            self.space = None
            self.n, self.cells, self.edges = len(p), self.t, np.zeros((0, 2), dtype=int)
            self.coords = p
        self._exterior()
        self._geometry()
        self.held = self._prescribed(prescribed)
        self._supported()
        self.electrodes = self._electrodes(electrodes, potential)
        self._assemble()
        self.load_u = self._mechanical_load(force, traction)
        self.load_q = self._electrical_load(charge, surface_charge)

    # geometry -----------------------------------------------------------------------------
    def _exterior(self):
        t = self.t
        local = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
        key = np.sort(local, axis=1)
        _uniq, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        exterior = local[counts[inverse.ravel()] == 1]
        self.exterior_key = {tuple(sorted(e)): tuple(e) for e in exterior.tolist()}

    def _geometry(self):
        grad, area, bary, weights, points = _p2.affine_geometry(self.mesh)
        self.weights = area[:, None] * weights[None, :]                          # (T, Q)
        self.points = points
        if self.order == 2:
            self.values = _p2.basis(bary)                                       # (Q, 6)
            self.gradients = _p2.basis_gradients(grad, bary)                    # (T, Q, 6, 2)
            centre = np.full((1, 3), 1.0 / 3.0)
            self.centre_gradients = _p2.basis_gradients(grad, centre)[:, 0]     # (T, 6, 2)
        else:
            self.values = bary                                                   # (Q, 3)
            self.gradients = np.broadcast_to(grad[:, None], (len(grad), len(bary), 3, 2))
            self.centre_gradients = grad

    def _edge_dofs(self, a, b):
        if self.order == 1:
            return [a, b]
        return [a, b, self.space.edge_dof[(min(a, b), max(a, b))]]

    def _tag_edges(self, tag, name):
        mesh = self.mesh
        if not isinstance(tag, str):
            raise ValueError(f"{name}: boundary tags are strings, got {tag!r}")
        if tag in mesh.boundary_edges:
            edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
            for a, b in edges.tolist():
                if (min(a, b), max(a, b)) not in self.exterior_key:
                    raise ValueError(f"{name} tag {tag!r} holds an edge ({a}, {b}) that is not on the exterior "
                                     "boundary")
            return edges
        if tag in mesh.boundary:
            nodes = set(np.asarray(mesh.boundary[tag], dtype=int).tolist())
            return np.array([e for e in self.exterior_key if e[0] in nodes and e[1] in nodes], dtype=int).reshape(-1, 2)
        raise ValueError(f"{name} tag {tag!r} is not a tag of mesh.boundary_edges or mesh.boundary")

    def _tag_dofs(self, tag, name):
        dofs = set()
        if tag in self.mesh.boundary and tag not in self.mesh.boundary_edges:
            dofs.update(np.asarray(self.mesh.boundary[tag], dtype=int).tolist())
        for a, b in self._tag_edges(tag, name).tolist():
            dofs.update(self._edge_dofs(a, b))
        return np.array(sorted(dofs), dtype=int)

    # mechanical boundary ------------------------------------------------------------------
    def _prescribed(self, prescribed):
        held = {}
        if prescribed is None:
            prescribed = {}
        if not isinstance(prescribed, Mapping):
            raise ValueError("prescribed_displacement must map boundary tags to displacements (m)")
        for tag, value in prescribed.items():
            dofs = self._tag_dofs(tag, "prescribed_displacement")
            if not len(dofs):
                raise ValueError(f"prescribed_displacement tag {tag!r} has no nodes")
            x, y = self.coords[dofs, 0], self.coords[dofs, 1]
            if callable(value):
                values = _vector_field(value, x, y, f"prescribed_displacement[{tag!r}]")
                comps = [values[:, 0], values[:, 1]]
            else:
                if isinstance(value, np.ndarray):
                    value = value.tolist()
                if not isinstance(value, (tuple, list)) or len(value) != 2:
                    raise ValueError(f"prescribed_displacement[{tag!r}] must be (u_x, u_y), either None to leave that "
                                     "component free, or a callback (x, y) -> (..., 2)")
                comps = [None if v is None else _scalar_field(v, x, y, f"prescribed_displacement[{tag!r}]")
                         for v in value]
            size = max([float(np.max(np.abs(c))) for c in comps if c is not None] + [0.0])
            for d, comp in enumerate(comps):
                if comp is None:
                    continue
                for dof, v in zip(dofs.tolist(), comp.tolist()):
                    key = d * self.n + dof
                    if key in held:
                        scale = max(abs(held[key]), abs(v), size)
                        if abs(held[key] - v) > 1e-12 * scale:
                            raise ValueError(f"prescribed_displacement gives component {d} at {self.coords[dof]} two "
                                             "different values")
                        continue
                    held[key] = v
        return held

    def _supported(self):
        """Refuse a rigid-body mode (two translations, one rotation) left free by the supports."""
        if not self.held:
            raise ValueError("prescribed_displacement leaves the body free to translate and rotate: hold enough "
                             "displacement components to remove the three rigid-body modes")
        centre = self.coords.mean(axis=0)
        size = np.max(np.ptp(self.coords, axis=0))
        rows = []
        for key in self.held:
            d, dof = divmod(key, self.n)
            x, y = (self.coords[dof] - centre) / size
            rows.append([1.0, 0.0, -y] if d == 0 else [0.0, 1.0, x])
        s = np.linalg.svd(np.array(rows), compute_uv=False)
        if len(s) < 3 or s[-1] <= 1e-10 * s[0]:
            raise ValueError("prescribed_displacement leaves a rigid-body mode (translation or rotation) free: hold "
                             "enough displacement components to remove all three")

    # electrodes ---------------------------------------------------------------------------
    def _potential(self, potential):
        """{dof: volts} of prescribed_electric_potential (tag -> constant or callback (x, y))."""
        held = {}
        if potential is None:
            return held
        if not isinstance(potential, Mapping):
            raise ValueError("prescribed_electric_potential must map boundary tags to potentials (V)")
        for tag, value in potential.items():
            dofs = self._tag_dofs(tag, "prescribed_electric_potential")
            if not len(dofs):
                raise ValueError(f"prescribed_electric_potential tag {tag!r} has no nodes")
            values = _scalar_field(value, self.coords[dofs, 0], self.coords[dofs, 1],
                                   f"prescribed_electric_potential[{tag!r}]")
            size = float(np.max(np.abs(values)))
            for dof, v in zip(dofs.tolist(), values.tolist()):
                if dof in held:
                    if abs(held[dof] - v) > 1e-12 * max(abs(held[dof]), abs(v), size):
                        raise ValueError(f"prescribed_electric_potential gives {self.coords[dof]} two different values")
                    continue
                held[dof] = v
        return held

    def _electrodes(self, electrodes, potential):
        self.potential = self._potential(potential)
        if electrodes is None:
            electrodes = {}
        if not isinstance(electrodes, Mapping):
            raise ValueError("electrodes must map names to (where, volts or None)")
        owner, out = {dof: None for dof in self.potential}, {}
        for name, spec in electrodes.items():
            if not isinstance(name, str):
                raise ValueError(f"electrode names are strings, got {name!r}")
            if not isinstance(spec, (tuple, list)) or len(spec) != 2:
                raise ValueError(f"electrodes[{name!r}] must be (where, volts or None)")
            where, volts = spec
            if isinstance(where, str):
                where = [where]
            if len(where) and all(isinstance(w, str) for w in where):
                dofs = np.unique(np.concatenate([self._tag_dofs(w, f"electrodes[{name!r}]") for w in where]))
            else:
                nodes = np.asarray(where)
                if nodes.dtype.kind not in "iu" or nodes.ndim != 1:
                    raise ValueError(f"electrodes[{name!r}]: where is a boundary tag, a list of tags or node ids")
                nodes = np.unique(nodes.astype(int))
                if len(nodes) and (nodes.min() < 0 or nodes.max() >= len(self.nodes)):
                    raise ValueError(f"electrodes[{name!r}] names a node outside the mesh")
                dofs = np.sort(_p2.extend(self.space, nodes)) if self.order == 2 else nodes
            if not len(dofs):
                raise ValueError(f"electrodes[{name!r}] has no nodes")
            if volts is not None:
                if isinstance(volts, bool):
                    raise ValueError(f"electrodes[{name!r}]: volts must be a real number or None")
                volts = _real_array(volts, f"electrodes[{name!r}] volts")
                if volts.shape != ():
                    raise ValueError(f"electrodes[{name!r}]: volts must be a real number or None, got shape "
                                     f"{volts.shape}")
                volts = float(volts)
            for dof in dofs.tolist():
                if dof in owner:
                    other = "prescribed_electric_potential" if owner[dof] is None else f"electrode {owner[dof]!r}"
                    raise ValueError(f"electrode {name!r} and {other} share the node or edge at {self.coords[dof]}")
                owner[dof] = name
            out[name] = (dofs, volts)
        if not self.potential and all(v is None for _d, v in out.values()):
            raise ValueError("nothing fixes the potential: give an electrode a voltage or prescribe the potential "
                             "somewhere (floating electrodes do not fix it)")
        self.owner = {dof: name for dof, name in owner.items() if name is not None}
        self.fixed_potential = owner
        return out

    # assembly -----------------------------------------------------------------------------
    def _strain_matrix(self, g):
        """(..., 3, 2k) strain-displacement rows for basis gradients (..., k, 2); columns [x dofs, y dofs]."""
        k = g.shape[-2]
        b = np.zeros(g.shape[:-2] + (3, 2 * k))
        b[..., 0, :k] = g[..., 0]
        b[..., 1, k:] = g[..., 1]
        b[..., 2, :k] = g[..., 1]
        b[..., 2, k:] = g[..., 0]
        return b

    def _assemble(self):
        w, g = self.weights, self.gradients
        b = self._strain_matrix(g)                                                    # (T, Q, 3, 2k)
        gp = np.swapaxes(g, -1, -2)                                                    # (T, Q, 2, k)
        ke = np.einsum("tq,tqai,tab,tqbj->tij", w, b, self.c2, b)
        ge = np.einsum("tq,tqai,tba,tqbj->tij", w, b, self.e2, gp)                     # B^T e2^T grad
        me = np.einsum("tq,tqai,tab,tqbj->tij", w, gp, self.eps2, gp)
        cells = self.cells
        udofs = np.concatenate([cells, cells + self.n], axis=1)                        # (T, 2k)

        def matrix(local, rows, cols, shape):
            r = np.repeat(rows, cols.shape[1], axis=1).ravel()
            c = np.tile(cols, (1, rows.shape[1])).ravel()
            return sp.csr_matrix((local.ravel(), (r, c)), shape)
        self.K = matrix(ke, udofs, udofs, (2 * self.n, 2 * self.n))
        self.G = matrix(ge, udofs, cells, (2 * self.n, self.n))
        self.M = matrix(me, cells, cells, (self.n, self.n))

    def _edge_quadrature(self, edges):
        p = self.nodes
        a, b = p[edges[:, 0]], p[edges[:, 1]]
        s = _EDGE_POINTS
        if self.order == 1:
            values = np.stack([1 - s, s], axis=1)
        else:
            values = np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1)
        points = a[:, None, :] + s[None, :, None] * (b - a)[:, None, :]
        length = np.linalg.norm(b - a, axis=1)
        dofs = np.array([self._edge_dofs(i, j) for i, j in edges.tolist()], dtype=int).reshape(len(edges), -1)
        return dofs, values, points, length

    def _mechanical_load(self, force, traction):
        load = np.zeros(2 * self.n)
        if force is not None:
            f = _vector_field(force, self.points[..., 0], self.points[..., 1], "body_force_density")
            for d in range(2):
                local = np.einsum("tq,qi,tq->ti", self.weights, self.values, f[..., d])
                load += np.bincount((self.cells + d * self.n).ravel(), local.ravel(), 2 * self.n)
        if traction is not None:
            if not isinstance(traction, Mapping):
                raise ValueError("traction must map boundary tags to tractions (Pa)")
            for tag, value in traction.items():
                edges = self._tag_edges(tag, "traction")
                if not len(edges):
                    raise ValueError(f"traction tag {tag!r} has no exterior edges")
                dofs, values, points, length = self._edge_quadrature(edges)
                tr = _vector_field(value, points[..., 0], points[..., 1], f"traction[{tag!r}]")
                for d in range(2):
                    local = np.einsum("s,si,bs,b->bi", _EDGE_WEIGHTS, values, tr[..., d], length)
                    load += np.bincount((dofs + d * self.n).ravel(), local.ravel(), 2 * self.n)
        return load

    def _electrical_load(self, charge, surface_charge):
        load = np.zeros(self.n)
        if charge is not None:
            rho = _scalar_field(charge, self.points[..., 0], self.points[..., 1], "free_charge_density")
            local = np.einsum("tq,qi,tq->ti", self.weights, self.values, rho)
            load += np.bincount(self.cells.ravel(), local.ravel(), self.n)
        if surface_charge is not None:
            if not isinstance(surface_charge, Mapping):
                raise ValueError("surface_charge_density must map boundary tags to C/m^2")
            for tag, value in surface_charge.items():
                edges = self._tag_edges(tag, "surface_charge_density")
                if not len(edges):
                    raise ValueError(f"surface_charge_density tag {tag!r} has no exterior edges")
                dofs, values, points, length = self._edge_quadrature(edges)
                for row in dofs.tolist():
                    if all(d in self.potential for d in row):
                        raise ValueError(f"surface_charge_density tag {tag!r} lies on prescribed_electric_potential")
                    names = {self.owner.get(d) for d in row}
                    if len(names) == 1 and None not in names:
                        raise ValueError(f"surface_charge_density tag {tag!r} lies on electrode {names.pop()!r}: an "
                                         "electrode's charge is a result")
                sigma = _scalar_field(value, points[..., 0], points[..., 1], f"surface_charge_density[{tag!r}]")
                local = np.einsum("s,si,bs,b->bi", _EDGE_WEIGHTS, values, sigma, length)
                load += np.bincount(dofs.ravel(), local.ravel(), self.n)
        return load

    # solve --------------------------------------------------------------------------------
    def solve(self):
        n, nu = self.n, 2 * self.n
        scale = np.sqrt(np.max(np.abs(self.c2)) / np.max(np.abs(self.eps2)))           # potential unit (V/m)
        A = sp.bmat([[self.K, scale * self.G], [scale * self.G.T, -scale ** 2 * self.M]], format="csr")
        b = np.concatenate([self.load_u, -scale * self.load_q])
        x = np.zeros(nu + n)
        index = np.full(nu + n, -1)                                                    # full dof -> reduced
        for key, v in self.held.items():
            x[key] = v
        free = [k for k in range(nu) if k not in self.held]
        index[free] = np.arange(len(free))
        count = len(free)
        for name, (dofs, volts) in self.electrodes.items():
            if volts is None:
                index[nu + dofs] = count
                count += 1
            else:
                x[nu + dofs] = volts / scale
        for dof, v in self.potential.items():
            x[nu + dof] = v / scale
        rest = np.setdiff1d(np.arange(n), np.array(list(self.fixed_potential), dtype=int))
        index[nu + rest] = count + np.arange(len(rest))
        count += len(rest)
        active = np.flatnonzero(index >= 0)
        P = sp.csr_matrix((np.ones(len(active)), (active, index[active])), (nu + n, count))
        system = (P.T @ A @ P).tocsc()
        rhs = P.T @ (b - A @ x)
        lu = splu(system, permc_spec=_ORDERING)
        y = lu.solve(rhs)
        for _ in range(_REFINEMENT_STEPS):
            y += lu.solve(rhs - system @ y)
        residual = system @ y - rhs
        bound = max(np.max(abs(system) @ np.abs(y) + np.abs(rhs)), np.finfo(float).tiny)
        if not np.all(np.isfinite(y)) or np.max(np.abs(residual)) > 1e-10 * bound:
            raise ValueError("piezoelectric solve failed the normalized residual tolerance (singular or "
                             "ill-conditioned)")
        x = x + P @ y
        r = A @ x - b
        u, phi = x[:nu], scale * x[nu:]
        reaction = np.zeros(nu)
        held = np.array(sorted(self.held), dtype=int)
        reaction[held] = r[held]
        electric = -r[nu:] / scale            # M phi - G^T u - q at every potential dof (C/m)
        charges = {name: float(np.sum(electric[dofs])) for name, (dofs, _v) in self.electrodes.items()}
        potentials = {name: float(phi[dofs[0]]) for name, (dofs, _v) in self.electrodes.items()}
        return u, phi, reaction, charges, potentials

    def fields(self, u, phi):
        g = self.centre_gradients                                                     # (T, k, 2)
        cells = self.cells
        ux, uy = u[:self.n][cells], u[self.n:][cells]
        strain = np.stack([np.einsum("ti,ti->t", ux, g[..., 0]), np.einsum("ti,ti->t", uy, g[..., 1]),
                           np.einsum("ti,ti->t", ux, g[..., 1]) + np.einsum("ti,ti->t", uy, g[..., 0])], axis=1)
        field = -np.einsum("ti,tid->td", phi[cells], g)
        stress = np.einsum("tab,tb->ta", self.c2, strain) - np.einsum("tba,tb->ta", self.e2, field)
        stress_zz = np.einsum("tb,tb->t", self.cz, strain) - np.einsum("tb,tb->t", self.ez, field)
        flux = np.einsum("tab,tb->ta", self.e2, strain) + np.einsum("tab,tb->ta", self.eps2, field)
        return strain, stress, stress_zz, field, flux

    def energy(self, u, phi):
        return 0.5 * float(u @ (self.K @ u) + phi @ (self.M @ phi))


def _solve(mesh, *, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity, electrodes=None,
           prescribed_displacement=None, prescribed_electric_potential=None, traction=None, surface_charge_density=None,
           body_force_density=None, free_charge_density=None, element_order=1):
    """The problem and its solution (u, phi, reaction, charges, potentials), for the tests."""
    for name, value in (("elasticity_tensor", elasticity_tensor),
                        ("piezoelectric_stress_coefficient", piezoelectric_stress_coefficient),
                        ("relative_permittivity", relative_permittivity),
                        ("body_force_density", body_force_density), ("free_charge_density", free_charge_density)):
        refuse_text(name, value)
    for name, value in (("prescribed_displacement", prescribed_displacement),
                        ("prescribed_electric_potential", prescribed_electric_potential), ("traction", traction),
                        ("surface_charge_density", surface_charge_density)):
        refuse_tagged_text(name, value)
    if isinstance(electrodes, str):
        refuse_text("electrodes", electrodes)
    if isinstance(electrodes, Mapping):
        for name, spec in electrodes.items():
            if isinstance(spec, (tuple, list)) and len(spec) == 2:
                refuse_text(f"electrodes[{name!r}] volts", spec[1])
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    materials = _materials(mesh, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity)
    problem = _Piezo(mesh, element_order, materials, electrodes, prescribed_displacement, prescribed_electric_potential,
                     traction, surface_charge_density, body_force_density, free_charge_density)
    return (problem, *problem.solve())


def solve_piezoelectric(mesh, *, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity,
                        electrodes=None,
                        prescribed_displacement=None, prescribed_electric_potential=None, traction=None,
                        surface_charge_density=None, body_force_density=None, free_charge_density=None,
                        element_order=1):
    """Solve 2D plane-strain linear static piezoelectricity; returns a :class:`PiezoelectricResult`.

    mesh: a connected galerkin.mesh.Mesh in metres, its (x, y) plane the material (1, 3) plane.
    elasticity_tensor: c^E, Voigt (6, 6) in Pa; piezoelectric_stress_coefficient: e, Voigt (3, 6)
        in C/m^2; relative_permittivity: eps^S / eps0, (3, 3) or an isotropic scalar. Each is a
        constant or {region name: value} over mesh.region_names. c^E and eps^S must be symmetric
        and positive definite on the in-plane components; in-plane/antiplane coupling is refused.
    electrodes: {name: (where, volts)}; where is a boundary tag, a list of tags or node ids (with
        element_order=2 the midpoints of the edges between them join); volts is a real number
        (prescribed potential) or None (a floating electrode: one unknown potential, zero total
        charge). Electrodes may not share a node; an electrode with a voltage or a prescribed
        potential fixes the potential.
    prescribed_electric_potential: {tag: V or callback (x, y) -> (...)}, a potential that need not be
        uniform (no charge is reported for it); it may not share a node with an electrode.
    prescribed_displacement: {tag: (u_x, u_y)}, either component None to leave it free (a roller),
        or a callback (x, y) -> (..., 2); the supports must remove all three rigid-body modes.
    traction: {tag: (2,) Pa or callback (x, y) -> (..., 2)}; surface_charge_density: {tag: C/m^2 or
        callback (x, y) -> (...)} on boundary edges that are not an electrode's; body_force_density
        (2,) N/m^3 or callback; free_charge_density C/m^3 or callback. Other boundary is traction
        free with zero normal D.
    element_order: 1 or 2, for displacement and potential alike.
    """
    problem, u, phi, reaction, charges, potentials = _solve(
        mesh, elasticity_tensor=elasticity_tensor, piezoelectric_stress_coefficient=piezoelectric_stress_coefficient,
        relative_permittivity=relative_permittivity, electrodes=electrodes,
        prescribed_displacement=prescribed_displacement, prescribed_electric_potential=prescribed_electric_potential,
        traction=traction,
        surface_charge_density=surface_charge_density, body_force_density=body_force_density,
        free_charge_density=free_charge_density, element_order=element_order)
    strain, stress, stress_zz, field, flux = problem.fields(u, phi)
    n = problem.n
    snapshot = Mesh(mesh.nodes.copy(), mesh.triangles.copy(), {k: v.copy() for k, v in mesh.boundary.items()},
                    {k: v.copy() for k, v in mesh.boundary_edges.items()},
                    None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)
    return PiezoelectricResult(
        mesh=snapshot, displacement=readonly_copy(np.stack([u[:n], u[n:]], axis=1)),
        electric_potential=readonly_copy(phi),
        edges=readonly_copy(problem.edges.astype(int)), strain=readonly_copy(strain), stress=readonly_copy(stress),
        stress_zz=readonly_copy(stress_zz), electric_field=readonly_copy(field),
        electric_flux_density=readonly_copy(flux),
        charge_per_depth=MappingProxyType(charges), electrode_potential=MappingProxyType(potentials),
        reaction_force_per_depth=readonly_copy(np.stack([reaction[:n], reaction[n:]], axis=1)),
        stored_energy_per_depth=problem.energy(u, phi))
