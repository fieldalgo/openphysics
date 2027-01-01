# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D linear static piezoelectricity on P1 or P2 (ten-node) tetrahedra, fully anisotropic.

Solves, on a galerkin.Mesh3D in metres, the coupled equilibrium and Gauss law

    -div sigma = f,     div D = rho,
    sigma = c^E S - e^T E,     D = e S + eps^S E,     E = -grad phi,

for the displacement u (m) and the electric potential phi (V), in the e-form with Voigt order
1 = xx, 2 = yy, 3 = zz, 4 = yz, 5 = xz, 6 = xy of the mesh axes and engineering shear strains
(S4 = 2 eps_yz). The constants c^E (6, 6), e (3, 6) and eps^S (3, 3) are taken as given, in the
mesh axes: no symmetry class is assumed, so a rotated crystal is its rotated tensors. It is the
3D counterpart of galerkin.piezoelectric (plane strain), with the same boundary contract.

Displacement and potential use the same Lagrange order: 1 (four-node) or 2 (ten-node,
galerkin.QuadraticMesh3D's numbering). Electrodes hold a prescribed voltage or float (one shared
unknown potential, zero total charge). The symmetric indefinite system ``[[K, G], [G^T, -M]]`` is
solved by sparse LU with two iterative-refinement steps. NumPy and SciPy only. See
docs/packages/galerkin/piezoelectric3d.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.constants import epsilon_0
from scipy import linalg as _linalg
from scipy.sparse.linalg import LinearOperator, eigsh
from .core.solve import splu

from . import _structural_eigen
from ._pivot_check import clearly_regular as _clearly_regular
from .core.backend import is_live
from .core.checks import positive_integer, readonly_copy, real_array
from .core.dissection import cross_section, dissected_factor, nested_dissection
from .core.eigen import arpack_search
from .core.materials import is_per_region
from .core.tets import refuse_subnormal_volumes as _refuse_subnormal_volumes
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D, TET10_EDGES
from ._elasticity3d import refuse_free_parts
from ._missing_modes import complete, negative_eigenvalues
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._resonant_correction import UNRESOLVED, corrected
from ._tetra_materials import region_property

__all__ = ["Piezoelectric3DResult", "PiezoelectricModes3DResult", "PiezoelectricHarmonic3DResult",
           "solve_piezoelectric_3d", "solve_piezoelectric_modes_3d", "solve_piezoelectric_harmonic_3d"]

_ORDERING = "MMD_AT_PLUS_A"     # SuperLU column ordering (symmetric structure)
#: The symmetric matrices are factored in a nested-dissection order when a section of the mesh has at least this many
#: couplings (``core.dissection.cross_section``). Below, making the order takes longer than it saves. Set on 32 P1 and
#: P2 meshes and judged on 28 others, flat, long and graded cells among them: none above lost more than 0.05 s, and
#: none below would have gained as much.
DISSECTION_COUPLINGS = 6000
_REFINEMENT_STEPS = 2           # iterative-refinement steps after the LU solve
_FORCE_CHUNK = 4096             # tetrahedra per block of the element forces
# a displacement or potential that is zero but for rounding is compared with this share of the one that the electric field
# or the strain would cause across an element
_NATURAL = 1e-3
_TRI_EDGES = TET10_EDGES[:3]    # face midpoint order 01, 12, 20 (QuadraticMesh3D.lift_faces)


# -- quadrature ---------------------------------------------------------------------------------

def _tet_rule(n):
    """Collapsed (Duffy) Gauss rule on the unit tetrahedron: barycentric (Q, 4), weights summing to 1.
    Exact for polynomials of degree <= 2 n - 3."""
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = (g + 1) / 2, w / 2
    u, v, t = np.meshgrid(g, g, g, indexing="ij")
    wu, wv, wt = np.meshgrid(w, w, w, indexing="ij")
    x = u
    y = v * (1 - u)
    z = t * (1 - u) * (1 - v)
    weight = (wu * wv * wt * (1 - u) ** 2 * (1 - v)).ravel() * 6
    bary = np.column_stack([1 - x.ravel() - y.ravel() - z.ravel(), x.ravel(), y.ravel(), z.ravel()])
    return bary, weight


def _tri_rule(n):
    """Collapsed Gauss rule on the unit triangle: barycentric (Q, 3), weights summing to 1 (degree 2 n - 2)."""
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = (g + 1) / 2, w / 2
    u, v = np.meshgrid(g, g, indexing="ij")
    wu, wv = np.meshgrid(w, w, indexing="ij")
    x, y = u.ravel(), (v * (1 - u)).ravel()
    weight = (wu * wv * (1 - u)).ravel() * 2
    return np.column_stack([1 - x - y, x, y]), weight


_VOLUME_BARY, _VOLUME_WEIGHTS = _tet_rule(4)       # degree 5: P2 mass, loads
_FACE_BARY, _FACE_WEIGHTS = _tri_rule(4)           # degree 6
_STIFF2_BARY = (1 - 1 / np.sqrt(5)) / 4 + np.eye(4) / np.sqrt(5)      # positive degree-2 rule
_STIFF2_WEIGHTS = np.full(4, 0.25)


def _tet_values(bary, order):
    """Shape values (Q, k) and barycentric derivatives (Q, k, 4) of the P1 or Tet10 basis."""
    if order == 1:
        return bary, np.broadcast_to(np.eye(4), (len(bary), 4, 4))
    start, end = TET10_EDGES.T
    values = np.column_stack((bary * (2 * bary - 1), 4 * bary[:, start] * bary[:, end]))
    deriv = np.zeros((len(bary), 10, 4))
    deriv[:, np.arange(4), np.arange(4)] = 4 * bary - 1
    edges = np.arange(4, 10)
    deriv[:, edges, start] = 4 * bary[:, end]
    deriv[:, edges, end] = 4 * bary[:, start]
    return values, deriv


def _tri_values(bary, order):
    if order == 1:
        return bary
    start, end = _TRI_EDGES.T
    return np.column_stack((bary * (2 * bary - 1), 4 * bary[:, start] * bary[:, end]))


# -- inputs -------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Piezoelectric3DResult(ResultSurface):
    """A 3D linear piezoelectric solution in SI.

    displacement (D, 3) m and electric_potential (D,) V at the degrees of freedom, whose positions
    are dof_coordinates (D, 3) m: the mesh nodes, then (element_order=2) the edge midpoints in
    galerkin.QuadraticMesh3D's order. Element fields, constant on P1 tetrahedra and the volume
    mean on P2 ones: strain (T, 6) Voigt (xx, yy, zz, yz, xz, xy, engineering shear), stress
    (T, 6) Pa in the same order, electric_field (T, 3) V/m and electric_flux_density (T, 3)
    C/m^2. charge {electrode: C}, the free charge on each electrode (zero on a floating one up
    to round-off); electrode_potential {electrode: V}. reaction_force (D, 3) N at the prescribed
    displacement components (zero elsewhere). stored_energy ``1/2 int (sigma:S + D.E)`` in J.
    Arrays are read-only.
    """
    mesh: Mesh3D
    element_order: int
    dof_coordinates: np.ndarray
    displacement: np.ndarray
    electric_potential: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    electric_field: np.ndarray
    electric_flux_density: np.ndarray
    charge: dict
    electrode_potential: dict
    reaction_force: np.ndarray
    stored_energy: float

    BASIS = "3d"
    PER_DEPTH_KIND = "charges, forces and energies"
    UNITS = MappingProxyType({
        "dof_coordinates": "m", "displacement": "m", "electric_potential": "V", "strain": "1", "stress": "Pa",
        "electric_field": "V/m", "electric_flux_density": "C/m^2", "charge": "C", "electrode_potential": "V",
        "reaction_force": "N", "stored_energy": "J"})


def _real_array(value, name):
    if is_live(value):
        raise TypeError(f"{name}: galerkin.piezoelectric3d takes NumPy values only")
    array = np.asarray(value)
    if array.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be real")
    array = array.astype(float)
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must be finite")
    return array


def _region_ids(mesh):
    names = mesh.region_names
    if mesh.regions is None or names is None:
        raise ValueError("a per-region material needs mesh.regions and mesh.region_names")
    return np.asarray(mesh.regions, dtype=int), list(names)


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
        return one(value, "")[None], np.zeros(mesh.num_tets, dtype=int)
    regions, names = _region_ids(mesh)
    unknown, missing = [k for k in value if k not in names], [n for n in names if n not in value]
    if unknown or missing:
        raise ValueError(f"{name} regions must match mesh.region_names exactly; missing {missing}, unknown {unknown}")
    return np.stack([one(value[n], f" in region {n!r}") for n in names]), regions


def _materials(mesh, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity):
    c, rc = _tensor(mesh, elasticity_tensor, (6, 6), "elasticity_tensor")
    e, re = _tensor(mesh, piezoelectric_stress_coefficient, (3, 6), "piezoelectric_stress_coefficient")
    k, rk = _tensor(mesh, relative_permittivity, (3, 3), "relative_permittivity")
    for label, table in (("elasticity_tensor", c), ("relative_permittivity", k)):
        for i, a in enumerate(table):
            where = "" if len(table) == 1 else f" (region {i})"
            scale = np.max(np.abs(a))
            if not np.all(np.abs(a - a.T) <= 1e-12 * scale):
                raise ValueError(f"{label}{where} must be symmetric")
            if scale == 0 or np.min(np.linalg.eigvalsh(a)) <= 0:
                raise ValueError(f"{label}{where} must be positive definite")
    return c[rc], e[re], epsilon_0 * k[rk]                          # (T, 6, 6), (T, 3, 6), (T, 3, 3)


def _field(value, points, shape, name):
    """value (constant or callback (x, y, z)) at points (..., 3) -> (..., *shape)."""
    raw = value(points[..., 0], points[..., 1], points[..., 2]) if callable(value) else value
    array = _real_array(raw, name)
    try:
        return np.broadcast_to(array, points.shape[:-1] + shape).astype(float)
    except ValueError:
        raise ValueError(f"{name} must give shape {shape} per point, got {array.shape}") from None


# -- the problem --------------------------------------------------------------------------------

class _Piezo3D:
    def __init__(self, mesh, order, materials, electrodes, prescribed, potential, traction, surface_charge, force,
                 charge, *, supports_required=True):
        if not isinstance(mesh, Mesh3D):
            raise ValueError("mesh must be a galerkin.Mesh3D")
        if isinstance(order, bool) or order not in (1, 2):
            raise ValueError("element_order must be 1 (linear) or 2 (quadratic), the same for displacement and "
                             "potential")
        mesh.check()
        if not mesh.num_tets:
            raise ValueError("the mesh has no tetrahedra")
        grad, volume = _tet_gradients(mesh)
        if not np.all(np.isfinite(grad)) or not np.all(np.isfinite(volume) & (volume > 0)):
            raise ValueError("the mesh needs finite tetrahedra with positive volumes")
        _refuse_subnormal_volumes(volume)
        self.mesh, self.order, self.grad, self.volume = mesh, order, grad, volume
        self.c, self.e, self.eps = materials
        if order == 2:
            self.quadratic = QuadraticMesh3D(mesh)
            self.coords, self.cells = np.asarray(self.quadratic.nodes), np.asarray(self.quadratic.tets)
        else:
            self.quadratic = None
            self.coords, self.cells = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)
        self.n = len(self.coords)
        self._connected()
        self.held = self._prescribed(prescribed)
        if supports_required:
            self.require_supports()
        self.electrodes = self._electrodes(electrodes, potential)
        self._assemble()
        self.load_u = self._mechanical_load(force, traction)
        self.load_q = self._electrical_load(charge, surface_charge)

    # geometry ---------------------------------------------------------------------------------
    def _connected(self):
        from scipy.sparse.csgraph import connected_components
        t = self.mesh.tets
        rows = np.repeat(np.arange(len(t)), 4)
        incidence = sp.csr_matrix((np.ones(t.size), (rows, t.ravel())), shape=(len(t), self.mesh.num_nodes))
        count, _ = connected_components(incidence.T @ incidence, directed=False)
        used = np.zeros(self.mesh.num_nodes, dtype=bool)
        used[t.ravel()] = True
        if count - int(np.count_nonzero(~used)) != 1:
            raise ValueError("the mesh must be connected")

    def _faces(self, tag, name):
        if not isinstance(tag, str):
            raise ValueError(f"{name}: face tags are strings, got {tag!r}")
        if tag not in self.mesh.tagged_faces:
            raise ValueError(f"{name} tag {tag!r} is not a tag of mesh.tagged_faces")
        faces = np.asarray(self.mesh.tagged_faces[tag], dtype=int).reshape(-1, 3)
        if self.order == 2 and len(faces):
            return self.quadratic.lift_faces(faces)
        return faces

    def _tag_dofs(self, tag, name):
        return np.unique(self._faces(tag, name))

    def _node_dofs(self, nodes, name, *, edges):
        nodes = np.asarray(nodes)
        if nodes.dtype.kind not in "iu" or nodes.ndim != 1:
            raise ValueError(f"{name}: node ids must be a 1D integer array")
        nodes = np.unique(nodes.astype(int))
        if len(nodes) and (nodes.min() < 0 or nodes.max() >= self.n):
            raise ValueError(f"{name} names a node outside the mesh")
        if self.order == 2 and edges and len(nodes) and nodes.max() < self.mesh.num_nodes:
            q = self.quadratic
            inside = np.isin(q.edges, nodes).all(axis=1)
            nodes = np.concatenate([nodes, self.mesh.num_nodes + np.flatnonzero(inside)])
        return np.sort(nodes)

    # mechanical boundary ----------------------------------------------------------------------
    def _prescribed(self, prescribed):
        held = {}
        if prescribed is None:
            return held
        if not isinstance(prescribed, Mapping):
            raise ValueError("prescribed_displacement must map face tags or node ids to displacements (m)")
        for key, value in prescribed.items():
            if isinstance(key, (int, np.integer)) and not isinstance(key, bool):
                dofs = self._node_dofs(np.array([key]), "prescribed_displacement", edges=False)
            else:
                dofs = self._tag_dofs(key, "prescribed_displacement")
            if not len(dofs):
                raise ValueError(f"prescribed_displacement[{key!r}] has no nodes")
            points = self.coords[dofs]
            if callable(value):
                values = _field(value, points, (3,), f"prescribed_displacement[{key!r}]")
                comps = [values[:, 0], values[:, 1], values[:, 2]]
            else:
                if isinstance(value, np.ndarray):
                    value = value.tolist()
                if not isinstance(value, (tuple, list)) or len(value) != 3:
                    raise ValueError(f"prescribed_displacement[{key!r}] must be (u_x, u_y, u_z), each None to leave "
                                     "that component free, or a callback (x, y, z) -> (..., 3)")
                comps = [None if v is None else _field(v, points, (), f"prescribed_displacement[{key!r}]")
                         for v in value]
            size = max([float(np.max(np.abs(c))) for c in comps if c is not None] + [0.0])
            for d, comp in enumerate(comps):
                if comp is None:
                    continue
                for dof, v in zip(dofs.tolist(), comp.tolist()):
                    k = d * self.n + dof
                    if k in held:
                        if abs(held[k] - v) > 1e-12 * max(abs(held[k]), abs(v), size):
                            raise ValueError(f"prescribed_displacement gives component {d} at {self.coords[dof]} two "
                                             "different values")
                        continue
                    held[k] = v
        return held

    def require_supports(self):
        """Refuse a rigid-body mode (three translations, three rotations) left free by the supports."""
        if not self.held:
            raise ValueError("prescribed_displacement leaves the body free to translate and rotate: hold enough "
                             "displacement components to remove the six rigid-body modes")
        centre = self.coords.mean(axis=0)
        size = np.max(np.ptp(self.coords, axis=0))
        rows = []
        for k in self.held:
            d, dof = divmod(k, self.n)
            x = (self.coords[dof] - centre) / size
            row = np.zeros(6)
            row[d] = 1.0
            # (omega x x)_d = eps_dij omega_i x_j
            for i in range(3):
                j = 3 - d - i
                if i != d and j != d and 0 <= j < 3:
                    sign = 1.0 if (d, i, j) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1.0
                    row[3 + i] = sign * x[j]
            rows.append(row)
        s = np.linalg.svd(np.array(rows), compute_uv=False)
        if len(s) < 6 or s[-1] <= 1e-10 * s[0]:
            raise ValueError("prescribed_displacement leaves a rigid-body mode (translation or rotation) free: hold "
                             "enough displacement components to remove all six")
        axes, dofs = np.divmod(np.fromiter(self.held, dtype=int, count=len(self.held)), self.n)
        refuse_free_parts(self.mesh if self.quadratic is None else self.quadratic, (3 * dofs + axes).tolist())

    # electrodes -------------------------------------------------------------------------------
    def _hold_faces(self, tag, what):
        """Remember the (sorted vertex) faces of a potential or electrode tag, for the surface-charge check."""
        faces = np.asarray(self.mesh.tagged_faces[tag], dtype=int).reshape(-1, 3)
        for key in map(tuple, np.sort(faces, axis=1).tolist()):
            self.held_faces[key] = what

    def _potential(self, potential):
        held = {}
        self.held_faces = {}
        if potential is None:
            return held
        if not isinstance(potential, Mapping):
            raise ValueError("prescribed_electric_potential must map face tags to potentials (V)")
        for tag, value in potential.items():
            dofs = self._tag_dofs(tag, "prescribed_electric_potential")
            if not len(dofs):
                raise ValueError(f"prescribed_electric_potential tag {tag!r} has no nodes")
            self._hold_faces(tag, None)
            values = _field(value, self.coords[dofs], (), f"prescribed_electric_potential[{tag!r}]")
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
                for w in where:
                    self._hold_faces(w, name)
            else:
                dofs = self._node_dofs(where, f"electrodes[{name!r}]", edges=True)
                vertices = set(dofs[dofs < self.mesh.num_nodes].tolist())
                for key in map(tuple, np.sort(self.mesh.boundary_faces(), axis=1).tolist()):
                    if vertices.issuperset(key):
                        self.held_faces[key] = name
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
                    raise ValueError(f"electrode {name!r} and {other} share the node at {self.coords[dof]}")
                owner[dof] = name
            out[name] = (dofs, volts)
        if not self.potential and all(v is None for _d, v in out.values()):
            raise ValueError("nothing fixes the potential: give an electrode a voltage or prescribe the potential "
                             "somewhere (floating electrodes do not fix it)")
        self.owner = {dof: name for dof, name in owner.items() if name is not None}
        self.fixed_potential = owner
        return out

    # assembly ---------------------------------------------------------------------------------
    def _gradients(self, bary):
        """Physical basis gradients (T, Q, k, 3) at barycentric points (Q, 4)."""
        _values, deriv = _tet_values(bary, self.order)
        return np.einsum("qkb,tbd->tqkd", deriv, self.grad)

    @staticmethod
    def _strain_matrix(g):
        """(..., 6, 3k) Voigt strain-displacement rows for gradients (..., k, 3); columns [x, y, z dofs]."""
        k = g.shape[-2]
        b = np.zeros(g.shape[:-2] + (6, 3 * k))
        x, y, z = slice(0, k), slice(k, 2 * k), slice(2 * k, 3 * k)
        b[..., 0, x] = g[..., 0]
        b[..., 1, y] = g[..., 1]
        b[..., 2, z] = g[..., 2]
        b[..., 3, y] = g[..., 2]
        b[..., 3, z] = g[..., 1]
        b[..., 4, x] = g[..., 2]
        b[..., 4, z] = g[..., 0]
        b[..., 5, x] = g[..., 1]
        b[..., 5, y] = g[..., 0]
        return b

    def _local(self):
        """Element matrices (ke, ge, me) and the displacement dof rows (T, 3k) of every tetrahedron."""
        if self.order == 1:
            bary, weights = np.full((1, 4), 0.25), np.ones(1)
        else:
            bary, weights = _STIFF2_BARY, _STIFF2_WEIGHTS
        g = self._gradients(bary)                                                     # (T, Q, k, 3)
        w = self.volume[:, None] * weights[None, :]                                    # (T, Q)
        b = self._strain_matrix(g)                                                     # (T, Q, 6, 3k)
        gp = np.swapaxes(g, -1, -2)                                                    # (T, Q, 3, k)
        ke = np.einsum("tq,tqai,tab,tqbj->tij", w, b, self.c, b, optimize=True)
        ge = np.einsum("tq,tqai,tba,tqbj->tij", w, b, self.e, gp, optimize=True)      # B^T e^T grad
        me = np.einsum("tq,tqai,tab,tqbj->tij", w, gp, self.eps, gp, optimize=True)
        cells = self.cells
        udofs = np.concatenate([cells, cells + self.n, cells + 2 * self.n], axis=1)   # (T, 3k)
        return ke, ge, me, udofs

    def element_forces(self, u, phi, eta=None, delta=None):
        """(forces (3n,), charges (n,), largest) of the element stresses and flux densities at u (3n,) and phi (n,).

        K u + G phi and G^T u - M phi, with the losses ``eta`` and ``delta`` where given, from differences to each element's
        first node: free of the rounding of the assembled matrices, which in a slender body moves its resonances.
        largest: the displacement gradient, the strain, and the strain and the potential gradient times the size of their
        element, each at its largest."""
        bary, weights = (np.full((1, 4), 0.25), np.ones(1)) if self.order == 1 else (_STIFF2_BARY, _STIFF2_WEIGHTS)
        _values, deriv = _tet_values(bary, self.order)
        n, kind = self.n, np.result_type(u, phi, float if eta is None and delta is None else complex)
        forces, charges = np.zeros((3, n), dtype=kind), np.zeros(n, dtype=kind)
        nodal, largest, length = u.reshape(3, n), np.zeros(4), np.cbrt(self.volume)

        def add(total, cells, values):
            total += np.bincount(cells.ravel(), values.real.ravel(), n)
            if np.iscomplexobj(values):
                total += 1j * np.bincount(cells.ravel(), values.imag.ravel(), n)

        for start in range(0, len(self.cells), _FORCE_CHUNK):
            part = slice(start, start + _FORCE_CHUNK)
            cells = self.cells[part]
            g = np.einsum("qkb,tbd->tqkd", deriv, self.grad[part])
            du = nodal[:, cells] - nodal[:, cells[:, :1]]                              # (3, T, k)
            h = np.einsum("itk,tqkj->tqij", du, g)
            strain = np.stack([h[..., 0, 0], h[..., 1, 1], h[..., 2, 2], h[..., 1, 2] + h[..., 2, 1],
                               h[..., 0, 2] + h[..., 2, 0], h[..., 0, 1] + h[..., 1, 0]], axis=-1)
            field = np.einsum("tk,tqkj->tqj", phi[cells] - phi[cells[:, :1]], g)       # grad phi
            stretch = np.max(np.abs(strain), axis=(1, 2))
            largest = np.maximum(largest, [np.max(np.abs(h)), np.max(stretch), np.max(stretch * length[part]),
                                           np.max(np.max(np.abs(field), axis=(1, 2)) * length[part])])
            elastic = np.einsum("tab,tqb->tqa", self.c[part], strain)
            electric = np.einsum("tab,tqb->tqa", self.eps[part], field)
            if eta is not None:
                elastic = elastic * (1 - 1j * eta[part, None, None])
            if delta is not None:
                electric = electric * (1 + 1j * delta[part, None, None])
            stress = elastic + np.einsum("tba,tqb->tqa", self.e[part], field)
            flux = np.einsum("tab,tqb->tqa", self.e[part], strain) - electric
            w = self.volume[part, None] * weights
            tensor = stress[..., [0, 5, 4, 5, 1, 3, 4, 3, 2]].reshape(stress.shape[:2] + (3, 3))
            local = np.einsum("tq,tqij,tqkj->itk", w, tensor, g)
            for d in range(3):
                add(forces[d], cells, local[d])
            add(charges, cells, np.einsum("tq,tqj,tqkj->tk", w, flux, g))
        return forces.ravel(), charges, largest

    @staticmethod
    def _matrix(local, rows, cols, shape):
        r = np.repeat(rows, cols.shape[1], axis=1).ravel()
        c = np.tile(cols, (1, rows.shape[1])).ravel()
        return sp.csr_matrix((local.ravel(), (r, c)), shape)

    def _assemble(self):
        ke, ge, me, udofs = self._local()
        cells, matrix = self.cells, self._matrix
        self.K = matrix(ke, udofs, udofs, (3 * self.n, 3 * self.n))
        self.G = matrix(ge, udofs, cells, (3 * self.n, self.n))
        self.M = matrix(me, cells, cells, (self.n, self.n))

    def loss_matrices(self, eta, delta):
        """(K_eta, M_delta): K and M assembled again with each tetrahedron's element matrix weighted by its
        mechanical loss factor (T,) and its loss tangent (T,); None for a factor that is None."""
        ke, _ge, me, udofs = self._local()
        cells, matrix = self.cells, self._matrix
        k = None if eta is None else matrix(ke * eta[:, None, None], udofs, udofs, (3 * self.n, 3 * self.n))
        m = None if delta is None else matrix(me * delta[:, None, None], cells, cells, (self.n, self.n))
        return k, m

    def mass_matrix(self, density):
        """Consistent mass (3n, 3n) for a per-tetrahedron density (T,) in kg/m^3."""
        values, _deriv = _tet_values(_VOLUME_BARY, self.order)
        local = np.einsum("t,q,qi,qj->tij", density * self.volume, _VOLUME_WEIGHTS, values, values)
        cells = self.cells
        rows = np.repeat(cells, cells.shape[1], axis=1).ravel()
        cols = np.tile(cells, (1, cells.shape[1])).ravel()
        scalar = sp.csr_matrix((local.ravel(), (rows, cols)), (self.n, self.n))
        return sp.block_diag([scalar, scalar, scalar], format="csr")

    def _volume_points(self):
        p = self.mesh.nodes[self.mesh.tets]                                            # (T, 4, 3)
        return np.einsum("qa,tad->tqd", _VOLUME_BARY, p)

    def _face_quadrature(self, tag, name):
        faces = self._faces(tag, name)
        corners = self.mesh.nodes[faces[:, :3]]
        area = 0.5 * np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1)
        points = np.einsum("qa,fad->fqd", _FACE_BARY, corners)
        values = _tri_values(_FACE_BARY, self.order)                                   # (Q, k)
        return faces, values, points, area

    def _mechanical_load(self, force, traction):
        load = np.zeros(3 * self.n)
        if force is not None:
            values, _ = _tet_values(_VOLUME_BARY, self.order)
            f = _field(force, self._volume_points(), (3,), "body_force_density")      # (T, Q, 3)
            for d in range(3):
                local = np.einsum("t,q,qi,tq->ti", self.volume, _VOLUME_WEIGHTS, values, f[..., d])
                load += np.bincount((self.cells + d * self.n).ravel(), local.ravel(), 3 * self.n)
        if traction is not None:
            if not isinstance(traction, Mapping):
                raise ValueError("traction must map face tags to tractions (Pa)")
            for tag, value in traction.items():
                faces, values, points, area = self._face_quadrature(tag, "traction")
                if not len(faces):
                    raise ValueError(f"traction tag {tag!r} has no faces")
                tr = _field(value, points, (3,), f"traction[{tag!r}]")
                for d in range(3):
                    local = np.einsum("q,qi,fq,f->fi", _FACE_WEIGHTS, values, tr[..., d], area)
                    load += np.bincount((faces + d * self.n).ravel(), local.ravel(), 3 * self.n)
        return load

    def _electrical_load(self, charge, surface_charge):
        load = np.zeros(self.n)
        if charge is not None:
            values, _ = _tet_values(_VOLUME_BARY, self.order)
            rho = _field(charge, self._volume_points(), (), "free_charge_density")
            local = np.einsum("t,q,qi,tq->ti", self.volume, _VOLUME_WEIGHTS, values, rho)
            load += np.bincount(self.cells.ravel(), local.ravel(), self.n)
        if surface_charge is not None:
            if not isinstance(surface_charge, Mapping):
                raise ValueError("surface_charge_density must map face tags to C/m^2")
            for tag, value in surface_charge.items():
                faces, values, points, area = self._face_quadrature(tag, "surface_charge_density")
                if not len(faces):
                    raise ValueError(f"surface_charge_density tag {tag!r} has no faces")
                for key in map(tuple, np.sort(faces[:, :3], axis=1).tolist()):
                    if key in self.held_faces:
                        what = self.held_faces[key]
                        if what is None:
                            raise ValueError(f"surface_charge_density tag {tag!r} lies on "
                                             "prescribed_electric_potential")
                        raise ValueError(f"surface_charge_density tag {tag!r} lies on electrode {what!r}: an "
                                         "electrode's charge is a result")
                sigma = _field(value, points, (), f"surface_charge_density[{tag!r}]")
                local = np.einsum("q,qi,fq,f->fi", _FACE_WEIGHTS, values, sigma, area)
                load += np.bincount(faces.ravel(), local.ravel(), self.n)
        return load

    # reduction ---------------------------------------------------------------------------------
    def scale(self):
        """The potential unit s (V/m) that balances the blocks: sqrt(max |c| / max |eps|)."""
        return float(np.sqrt(np.max(np.abs(self.c)) / np.max(np.abs(self.eps))))

    def reduction(self, scale, *, fixed_volts=True):
        """(P, x0): full scaled vector = x0 + P y, y the reduced unknowns (free u, floating, free phi)."""
        n, nu = self.n, 3 * self.n
        x = np.zeros(nu + n)
        index = np.full(nu + n, -1)
        for k, v in self.held.items():
            x[k] = v
        free = np.setdiff1d(np.arange(nu), np.fromiter(self.held, dtype=int, count=len(self.held)))
        index[free] = np.arange(len(free))
        count = len(free)
        for _name, (dofs, volts) in self.electrodes.items():
            if volts is None:
                index[nu + dofs] = count
                count += 1
            elif fixed_volts:
                x[nu + dofs] = volts / scale
        for dof, v in self.potential.items():
            if fixed_volts:
                x[nu + dof] = v / scale
        rest = np.setdiff1d(np.arange(n), np.fromiter(self.fixed_potential, dtype=int, count=len(self.fixed_potential)))
        index[nu + rest] = count + np.arange(len(rest))
        count += len(rest)
        active = np.flatnonzero(index >= 0)
        P = sp.csr_matrix((np.ones(len(active)), (active, index[active])), (nu + n, count))
        return P, x, len(free)

    # solve ------------------------------------------------------------------------------------
    def solve(self):
        n, nu = self.n, 3 * self.n
        scale = self.scale()
        A = sp.bmat([[self.K, scale * self.G], [scale * self.G.T, -scale ** 2 * self.M]], format="csr")
        b = np.concatenate([self.load_u, -scale * self.load_q])
        P, x, _free = self.reduction(scale)
        system = (P.T @ A @ P).tocsc()
        rhs = P.T @ (b - A @ x)
        y = _factor_solve(system, rhs, "piezoelectric", _Placed(self, P).factor(system))
        x = x + P @ y
        r = A @ x - b
        u, phi = x[:nu], scale * x[nu:]
        reaction = np.zeros(nu)
        held = np.fromiter(sorted(self.held), dtype=int, count=len(self.held))
        reaction[held] = r[held]
        electric = -r[nu:] / scale            # M phi - G^T u - q at every potential dof (C)
        charges = {name: float(np.sum(electric[dofs])) for name, (dofs, _v) in self.electrodes.items()}
        potentials = {name: float(phi[dofs[0]]) for name, (dofs, _v) in self.electrodes.items()}
        return u, phi, reaction, charges, potentials

    def fields(self, u, phi):
        """Element strain, stress, field and flux density at the centroid (the P2 volume mean)."""
        g = self._gradients(np.full((1, 4), 0.25))[:, 0]                              # (T, k, 3)
        cells = self.cells
        disp = np.stack([u[d * self.n:(d + 1) * self.n][cells] for d in range(3)], axis=-1)   # (T, k, 3)
        grad_u = np.einsum("tki,tkj->tij", disp, g)                                    # du_i/dx_j
        strain = np.stack([grad_u[:, 0, 0], grad_u[:, 1, 1], grad_u[:, 2, 2], grad_u[:, 1, 2] + grad_u[:, 2, 1],
                           grad_u[:, 0, 2] + grad_u[:, 2, 0], grad_u[:, 0, 1] + grad_u[:, 1, 0]], axis=1)
        field = -np.einsum("tk,tkd->td", phi[cells], g)
        stress = np.einsum("tab,tb->ta", self.c, strain) - np.einsum("tba,tb->ta", self.e, field)
        flux = np.einsum("tab,tb->ta", self.e, strain) + np.einsum("tab,tb->ta", self.eps, field)
        return strain, stress, field, flux

    def energy(self, u, phi):
        return 0.5 * float(u @ (self.K @ u) + phi @ (self.M @ phi))


def _dissects(matrix, points):
    return cross_section(matrix, points)[1] >= DISSECTION_COUPLINGS


class _Placed:
    """Factors of the symmetric matrices of one reduction P: in a nested-dissection order of the unknowns' nodes with
    diagonal pivots preferred (``core.dissection``), made once for each size of matrix; on a small mesh, and when that
    factor fails its checks, in SuperLU's minimum-degree order with partial pivoting."""

    def __init__(self, problem, P):
        if not P.shape[1]:
            raise ValueError("piezoelectric: the supports and electrodes hold every node, so nothing is left to solve. One layer of linear elements "
                             "between held faces cannot follow the bulging of its sides, and its force would come out 5 to 17 % too small: use two "
                             "or more layers of elements between them, or element_order 2")
        columns = P.tocsc()
        # a floating electrode's one potential takes the place of its first node
        self.nodes = columns.indices[columns.indptr[:-1]] % problem.n
        self.points = problem.coords[self.nodes]
        self.orders = {}

    def factor(self, matrix, unknowns=slice(None)):
        """The factor of ``matrix``, whose rows are the ``unknowns`` of the reduction."""
        points = self.points[unknowns]
        if _dissects(matrix, points):
            size = matrix.shape[0]
            if size not in self.orders:
                self.orders[size] = nested_dissection(matrix, points, self.nodes[unknowns])
            lu = dissected_factor(splu, matrix, points, order=self.orders[size], accepted=_clearly_regular)
            if lu is not None:
                return lu
        return splu(matrix, permc_spec=_ORDERING)


def _factor_solve(system, rhs, what, lu):
    y = lu.solve(rhs)
    for _ in range(_REFINEMENT_STEPS):
        y += lu.solve(rhs - system @ y)
    residual = system @ y - rhs
    bound = max(np.max(abs(system) @ np.abs(y) + np.abs(rhs)), np.finfo(float).tiny)
    if not np.all(np.isfinite(y)) or np.max(np.abs(residual)) > 1e-10 * bound:
        raise ValueError(f"{what} solve failed the normalized residual tolerance (singular or ill-conditioned)")
    return y


def _refuse_inputs(*, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity, electrodes,
                   prescribed_displacement, prescribed_electric_potential, traction, surface_charge_density,
                   body_force_density, free_charge_density, **scalars):
    for name, value in (("elasticity_tensor", elasticity_tensor),
                        ("piezoelectric_stress_coefficient", piezoelectric_stress_coefficient),
                        ("relative_permittivity", relative_permittivity),
                        ("body_force_density", body_force_density), ("free_charge_density", free_charge_density),
                        *scalars.items()):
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


def _problem(mesh, *, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity, electrodes=None,
             prescribed_displacement=None, prescribed_electric_potential=None, traction=None,
             surface_charge_density=None, body_force_density=None, free_charge_density=None, element_order=1,
             supports_required=True):
    _refuse_inputs(elasticity_tensor=elasticity_tensor,
                   piezoelectric_stress_coefficient=piezoelectric_stress_coefficient,
                   relative_permittivity=relative_permittivity, electrodes=electrodes,
                   prescribed_displacement=prescribed_displacement,
                   prescribed_electric_potential=prescribed_electric_potential, traction=traction,
                   surface_charge_density=surface_charge_density, body_force_density=body_force_density,
                   free_charge_density=free_charge_density)
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.Mesh3D")
    materials = _materials(mesh, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity)
    return _Piezo3D(mesh, element_order, materials, electrodes, prescribed_displacement, prescribed_electric_potential,
                    traction, surface_charge_density, body_force_density, free_charge_density,
                    supports_required=supports_required)


def _snapshot(mesh):
    return Mesh3D(mesh.nodes.copy(), mesh.tets.copy(),
                  boundary={k: v.copy() for k, v in mesh.boundary.items()},
                  regions=None if mesh.regions is None else mesh.regions.copy(),
                  region_names=mesh.region_names,
                  tagged_faces={k: v.copy() for k, v in mesh.tagged_faces.items()},
                  interfaces={k: v.copy() for k, v in mesh.interfaces.items()},
                  interface_names=mesh.interface_names,
                  interior_faces={k: v.copy() for k, v in mesh.interior_faces.items()})


def solve_piezoelectric_3d(mesh, *, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity,
                           electrodes=None, prescribed_displacement=None, prescribed_electric_potential=None,
                           traction=None, surface_charge_density=None, body_force_density=None,
                           free_charge_density=None, element_order=1):
    """Solve 3D linear static piezoelectricity; returns a :class:`Piezoelectric3DResult`.

    mesh: a connected galerkin.Mesh3D in metres with tagged_faces.
    elasticity_tensor: c^E, Voigt (6, 6) in Pa; piezoelectric_stress_coefficient: e, Voigt (3, 6)
        in C/m^2; relative_permittivity: eps^S / eps0, (3, 3) or an isotropic scalar. All in the
        mesh axes (rotate a crystal's tensors yourself), each a constant or {region name: value}
        over mesh.region_names. c^E and eps^S must be symmetric positive definite.
    electrodes: {name: (where, volts)}; where is a face tag, a list of tags or node ids (with
        element_order=2 the midpoints of the edges between two of the nodes join, unless the ids name edge nodes
        themselves, from mesh.num_nodes on as in QuadraticMesh3D(mesh)); volts is a real
        number (prescribed potential) or None (a floating electrode: one unknown potential, zero
        total charge). Electrodes may not share a node; an electrode with a voltage or a prescribed
        potential fixes the potential.
    prescribed_electric_potential: {tag: V or callback (x, y, z) -> (...)}, a potential that need not
        be uniform (no charge is reported for it); it may not share a node with an electrode.
    prescribed_displacement: {face tag or node id: (u_x, u_y, u_z)}, any component None to leave it
        free (a roller), or a callback (x, y, z) -> (..., 3); a node id holds that node only (with element_order=2 also an edge node). The
        supports must remove all six rigid-body modes, and those of every part that meets the rest only along a line or
        at a point.
    traction: {tag: (3,) Pa or callback (x, y, z) -> (..., 3)}; surface_charge_density: {tag: C/m^2
        or callback} on faces that are not an electrode's; body_force_density (3,) N/m^3 or callback;
        free_charge_density C/m^3 or callback. Other boundary is traction free with zero normal D.
    element_order: 1 or 2, for displacement and potential alike.
    """
    problem = _problem(
        mesh, elasticity_tensor=elasticity_tensor, piezoelectric_stress_coefficient=piezoelectric_stress_coefficient,
        relative_permittivity=relative_permittivity, electrodes=electrodes,
        prescribed_displacement=prescribed_displacement, prescribed_electric_potential=prescribed_electric_potential,
        traction=traction, surface_charge_density=surface_charge_density, body_force_density=body_force_density,
        free_charge_density=free_charge_density, element_order=element_order)
    u, phi, reaction, charges, potentials = problem.solve()
    strain, stress, field, flux = problem.fields(u, phi)
    n = problem.n
    return Piezoelectric3DResult(
        mesh=_snapshot(mesh), element_order=int(element_order), dof_coordinates=readonly_copy(problem.coords),
        displacement=readonly_copy(u.reshape(3, n).T), electric_potential=readonly_copy(phi),
        strain=readonly_copy(strain), stress=readonly_copy(stress), electric_field=readonly_copy(field),
        electric_flux_density=readonly_copy(flux), charge=MappingProxyType(charges),
        electrode_potential=MappingProxyType(potentials),
        reaction_force=readonly_copy(reaction.reshape(3, n).T), stored_energy=problem.energy(u, phi))


# -- stage 2: modes and harmonic response -------------------------------------------------------

@dataclass(frozen=True, eq=False)
class PiezoelectricModes3DResult(ResultSurface):
    """Ascending undamped natural frequencies of a piezoelectric solid with its electrodes shorted or open.

    frequency (K,) Hz; mass_normalized_displacement (K, D, 3) and mass_normalized_electric_potential (K, D) at
    dof_coordinates (D, 3) m, scaled so that u^T M u = 1; electrode_potential {electrode: (K,)} of the same
    scaling (zero on shorted electrodes, the shared potential of floating ones); relative_residual (K,) of the
    condensed eigen equation, |K x + G phi - lambda M x| / (|K x| + (|lambda| + k) |M x|) with k = max diag K /
    max diag M, so that rigid-body modes are measured on the operator's scale. A body free to move has rigid-body modes near 0 Hz.
    """
    element_order: int
    dof_coordinates: np.ndarray
    frequency: np.ndarray
    mass_normalized_displacement: np.ndarray
    mass_normalized_electric_potential: np.ndarray
    electrode_potential: dict
    relative_residual: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"dof_coordinates": "m", "frequency": "Hz",
                              "mass_normalized_displacement": "1/kg^(1/2)",
                              "mass_normalized_electric_potential": "V/(m kg^(1/2))",
                              "electrode_potential": "V/(m kg^(1/2))", "relative_residual": "1"})


@dataclass(frozen=True, eq=False)
class PiezoelectricHarmonic3DResult(ResultSurface):
    """Steady harmonic response of a lossless piezoelectric solid, phasors in exp(-i omega t).

    frequency (F,) Hz in input order; displacement (F, D, 3) m and electric_potential (F, D) V at
    dof_coordinates (D, 3) m; charge {electrode: (F,) C} and electrode_potential {electrode: (F,) V};
    electrode_current {electrode: (F,) A} = -i omega charge, the current into the electrode; reaction_force
    (F, D, 3) N at the prescribed displacement components.
    """
    element_order: int
    dof_coordinates: np.ndarray
    frequency: np.ndarray
    displacement: np.ndarray
    electric_potential: np.ndarray
    charge: dict
    electrode_potential: dict
    electrode_current: dict
    reaction_force: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"dof_coordinates": "m", "frequency": "Hz", "displacement": "m",
                              "electric_potential": "V", "charge": "C", "electrode_potential": "V",
                              "electrode_current": "A", "reaction_force": "N"})


def _reduced_blocks(problem, scale):
    """Reduced K (free u), G and M (free and floating potential), the reduction and the free-u count."""
    A = sp.bmat([[problem.K, scale * problem.G], [scale * problem.G.T, -scale ** 2 * problem.M]], format="csr")
    P, x0, free = problem.reduction(scale, fixed_volts=False)
    S = (P.T @ A @ P).tocsr()
    return S, P, x0, free


def _zero_volts(electrodes, potential, what):
    if isinstance(electrodes, Mapping):
        for name, spec in electrodes.items():
            if isinstance(spec, (tuple, list)) and len(spec) == 2 and spec[1] is not None:
                volts = spec[1]
                if not isinstance(volts, bool) and np.ndim(volts) == 0 and np.isreal(volts) and float(volts) != 0.0:
                    raise ValueError(f"{what}: electrodes[{name!r}] must be 0 V (shorted) or None (open), got {volts!r}")
    if potential:
        raise ValueError(f"{what}: prescribed_electric_potential is not accepted; short an electrode at 0 V instead")


def solve_piezoelectric_modes_3d(mesh, *, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity,
                                 mass_density, electrodes, prescribed_displacement=None, mode_count=1,
                                 element_order=1):
    """Lowest undamped natural frequencies of a 3D piezoelectric solid; returns a :class:`PiezoelectricModes3DResult`.

    Materials, mesh, electrodes and supports as in :func:`solve_piezoelectric_3d`; mass_density in kg/m^3 (a
    scalar or {region: value}). An electrode at 0 V is shorted, one with volts None is open (floating); other
    voltages and prescribed potentials are refused. Supports are optional: rigid-body modes come out near 0 Hz.
    The potential is condensed exactly, K* = K + G M^-1 G^T, and K* x = omega^2 M_u x is solved by shift-invert
    Lanczos (dense below 600 free displacement components). mode_count: how many of the lowest modes.
    """
    refuse_text("mass_density", mass_density)
    refuse_text("mode_count", mode_count)
    count = positive_integer(mode_count, "mode_count")
    _zero_volts(electrodes, None, "solve_piezoelectric_modes_3d")
    problem = _problem(
        mesh, elasticity_tensor=elasticity_tensor, piezoelectric_stress_coefficient=piezoelectric_stress_coefficient,
        relative_permittivity=relative_permittivity, electrodes=electrodes,
        prescribed_displacement=prescribed_displacement, element_order=element_order, supports_required=False)
    density = region_property(mesh, mass_density, "mass_density", positive=True)
    scale = problem.scale()
    S, P, _x0, free = _reduced_blocks(problem, scale)
    if count > free:
        raise ValueError(f"mode_count must not exceed the number of free displacement components ({free})")
    nu = 3 * problem.n
    Pu = P[:nu, :free]
    mass = (Pu.T @ problem.mass_matrix(density) @ Pu).tocsc()
    K = S[:free, :free].tocsc()
    G = S[:free, free:].tocsc()
    M = (-S[free:, free:]).tocsc()
    if free <= 600:
        Kd, Gd, Md = K.toarray(), G.toarray(), M.toarray()
        kstar = Kd + Gd @ np.linalg.solve(Md, Gd.T)
        kstar = 0.5 * (kstar + kstar.T)
        values, vectors = _linalg.eigh(kstar, mass.toarray(), subset_by_index=(0, count - 1))
    else:
        placed = _Placed(problem, P)
        m_lu = placed.factor(M, slice(free, None))
        reference = float(np.max(K.diagonal()) / np.max(mass.diagonal()))
        sigma = -1e-6 * reference
        shifted = sp.bmat([[K - sigma * mass, G], [G.T, -M]], format="csc")
        s_lu = placed.factor(shifted)
        rest = M.shape[0]
        opinv = LinearOperator((free, free), dtype=float,
                               matvec=lambda b: s_lu.solve(np.concatenate([np.ravel(b), np.zeros(rest)]))[:free])
        kop = LinearOperator((free, free), dtype=float, matvec=lambda x: K @ x + G @ m_lu.solve(G.T @ np.ravel(x)))
        values, vectors = arpack_search(eigsh, kop, k=count, M=mass, sigma=sigma, which="LM", OPinv=opinv,
                                        v0=np.ones(free), tol=0.0)
        order = np.argsort(values)
        values, vectors = values[order], vectors[:, order]

        # the start vector of ones has the symmetry of the body: a mode of another one can be missed
        def count_below(cut):
            negative = negative_eigenvalues(sp.bmat([[K - cut * mass, G], [G.T, -M]], format="csc"),
                                            placed.orders.get(shifted.shape[0]))
            return None if negative is None else negative - rest
        values, vectors = complete(values, vectors, mass=mass, shift=sigma, inverse=opinv.matvec, count_below=count_below)
        # mass-normalize (ARPACK returns M-orthonormal vectors up to round-off)
        vectors = vectors / np.sqrt(np.einsum("ik,ik->k", vectors, mass @ vectors))
        m_solve = m_lu.solve
    if free <= 600:
        m_solve = lambda b: np.linalg.solve(Md, b)                                        # noqa: E731
    potentials = np.stack([m_solve(G.T @ vectors[:, k]) for k in range(count)], axis=1)  # reduced, scaled phi
    reference = float(np.max(K.diagonal()) / np.max(mass.diagonal()))                  # operator scale, 1/s^2
    residual = np.array([
        np.linalg.norm(K @ vectors[:, k] + G @ potentials[:, k] - values[k] * (mass @ vectors[:, k]))
        / (np.linalg.norm(K @ vectors[:, k]) + (abs(values[k]) + reference) * np.linalg.norm(mass @ vectors[:, k]))
        for k in range(count)])
    full = P @ np.vstack([vectors, potentials])                                           # (nu + n, K)
    n = problem.n
    shapes = full[:nu].T.reshape(count, 3, n).transpose(0, 2, 1)
    phi = scale * full[nu:].T
    electrode = {name: phi[:, dofs[0]].copy() for name, (dofs, _v) in problem.electrodes.items()}
    if not (np.all(np.isfinite(values)) and np.all(np.isfinite(full))):
        raise ValueError("piezoelectric modal solve produced nonfinite results")
    if problem.order == 1:
        _structural_eigen.warn_piezoelectric_locking([1 - one.deflection_ratio for one in _structural_eigen.strain_jumps(
            mesh, shapes, elasticity_tensor, problem.c)])
    return PiezoelectricModes3DResult(
        element_order=int(element_order), dof_coordinates=readonly_copy(problem.coords),
        frequency=readonly_copy(np.sqrt(np.maximum(values, 0.0)) / (2 * np.pi)),
        mass_normalized_displacement=readonly_copy(shapes), mass_normalized_electric_potential=readonly_copy(phi),
        electrode_potential=MappingProxyType({k: readonly_copy(v) for k, v in electrode.items()}),
        relative_residual=readonly_copy(residual))


def _loss_factor(mesh, value, label):
    """(T,) loss factors in [0, 1] from a scalar or a region table, or None when absent or zero everywhere."""
    if value is None:
        return None
    refuse_text(label, value)
    if isinstance(value, Mapping):
        for key, v in value.items():
            if isinstance(v, (complex, np.complexfloating)):
                raise ValueError(f"{label}[{key!r}] must be a finite real scalar")
    elif isinstance(value, (complex, np.complexfloating)):
        raise ValueError(f"{label} must be a finite real scalar")
    values = region_property(mesh, value, label, positive=False)
    if np.any(values < 0) or np.any(values > 1):
        raise ValueError(f"{label} must be between 0 and 1 (a loss factor)")
    return values if np.any(values > 0) else None


def solve_piezoelectric_harmonic_3d(mesh, *, elasticity_tensor, piezoelectric_stress_coefficient,
                                    relative_permittivity, mass_density, frequency, electrodes=None,
                                    prescribed_displacement=None, prescribed_electric_potential=None, traction=None,
                                    surface_charge_density=None, body_force_density=None, free_charge_density=None,
                                    element_order=1, mechanical_loss_factor=None, loss_tangent=None):
    """Steady harmonic response of a 3D piezoelectric solid, lossless or with material loss factors; returns a
    :class:`PiezoelectricHarmonic3DResult`.

    Inputs as in :func:`solve_piezoelectric_3d`, all real amplitudes in phase with exp(-i omega t), plus
    mass_density (kg/m^3, scalar or region table) and frequency, a nonempty 1D sequence of frequencies in Hz
    (> 0, or 0 with supports that remove the rigid-body modes). Supports are optional above 0 Hz. Each frequency
    solves [[K - omega^2 M_u, G], [G^T, -M]] by sparse LU; without loss a frequency at an undamped resonance is
    refused.

    mechanical_loss_factor eta and loss_tangent tan delta (each a scalar or region table in [0, 1], default None)
    are frequency-independent material losses of a passive solid in exp(-i omega t): c^E (1 - i eta) and
    eps^S (1 + i tan delta); the piezoelectric coefficients stay real. The system is then
    [[K - i K_eta - omega^2 M_u, G], [G^T, -(M + i M_delta)]], finite at resonance. When both are None or zero
    everywhere, the lossless real solve runs unchanged.
    """
    refuse_text("mass_density", mass_density)
    refuse_text("frequency", frequency)
    frequencies = real_array(frequency, "frequency")
    if frequencies.ndim != 1 or not frequencies.size or np.any(frequencies < 0):
        raise ValueError("frequency must be a nonempty 1D array of nonnegative frequencies in Hz")
    problem = _problem(
        mesh, elasticity_tensor=elasticity_tensor, piezoelectric_stress_coefficient=piezoelectric_stress_coefficient,
        relative_permittivity=relative_permittivity, electrodes=electrodes,
        prescribed_displacement=prescribed_displacement, prescribed_electric_potential=prescribed_electric_potential,
        traction=traction, surface_charge_density=surface_charge_density, body_force_density=body_force_density,
        free_charge_density=free_charge_density, element_order=element_order, supports_required=False)
    density = region_property(mesh, mass_density, "mass_density", positive=True)
    eta = _loss_factor(mesh, mechanical_loss_factor, "mechanical_loss_factor")
    delta = _loss_factor(mesh, loss_tangent, "loss_tangent")
    lossy = eta is not None or delta is not None
    if np.any(frequencies == 0):
        problem.require_supports()
    n, nu = problem.n, 3 * problem.n
    scale = problem.scale()
    mass = problem.mass_matrix(density)
    b = np.concatenate([problem.load_u, -scale * problem.load_q])
    P, x0, _free = problem.reduction(scale)
    placed = _Placed(problem, P)
    count = len(frequencies)
    dtype, number = (complex, complex) if lossy else (float, float)
    disp = np.zeros((count, n, 3), dtype=dtype)
    pot = np.zeros((count, n), dtype=dtype)
    reaction = np.zeros((count, n, 3), dtype=dtype)
    charges = {name: np.zeros(count, dtype=dtype) for name in problem.electrodes}
    potentials = {name: np.zeros(count, dtype=dtype) for name in problem.electrodes}
    held = np.fromiter(sorted(problem.held), dtype=int, count=len(problem.held))
    energy, inertia, work = np.zeros((count, 2)), np.zeros((count, 2)), np.zeros(count)
    stiffness, permittivity = problem.K, problem.M
    if lossy:
        k_eta, m_delta = problem.loss_matrices(eta, delta)
        if k_eta is not None:
            stiffness = problem.K - 1j * k_eta
        if m_delta is not None:
            permittivity = problem.M + 1j * m_delta
    coupling = float(np.max(np.abs(problem.e)))
    natural_displacement = coupling / float(np.max(np.abs(problem.c)))              # m per V: strain times length per volt
    natural_potential = coupling / float(np.max(np.abs(problem.eps)))               # V per m of strain times length
    floor = [0.0, 0.0]
    for j, hz in enumerate(frequencies):
        omega = 2 * np.pi * float(hz)
        A = sp.bmat([[stiffness - omega ** 2 * mass, scale * problem.G],
                     [scale * problem.G.T, -scale ** 2 * permittivity]], format="csr")
        system = (P.T @ A @ P).tocsc()
        rhs = P.T @ (b - A @ x0)
        what = f"piezoelectric harmonic ({hz:g} Hz)"
        try:
            lu = placed.factor(system)
        except RuntimeError as exc:                                     # exactly singular factor
            raise ValueError(f"piezoelectric harmonic solve is singular at {hz:g} Hz (an undamped resonance)") from exc
        solved = _factor_solve(system, rhs, what, lu)

        def elastic(x):
            force, charge, largest = problem.element_forces(x[:nu], x[nu:] * scale, eta, delta)
            return np.concatenate([force, scale * charge]), largest

        def natural(largest):                    # the least sizes of u and phi / scale that a correction is compared with
            return _NATURAL * natural_displacement * largest[3], _NATURAL * natural_potential * largest[2] / scale

        def forces(x):
            value = elastic(x)[0]
            value[:nu] -= omega ** 2 * (mass @ x[:nu])
            return value

        def unbalanced(y):
            value, largest = elastic(x0 + P @ y)
            floor[:] = natural(largest)
            value[:nu] -= omega ** 2 * (mass @ (x0 + P @ y)[:nu])
            return P.T @ (value - b)

        def sizes(step, y):
            d, x = P @ step, x0 + P @ y
            return max(np.max(np.abs(d[f])) / max(np.max(np.abs(x[f])), least) if np.any(d[f]) else 0.0
                       for f, least in zip((slice(0, nu), slice(nu, None)), floor))

        def moved(y):
            value, largest = elastic(x0 + P @ y)
            turning = largest[0] / largest[1] if largest[1] else 1.0
            return np.finfo(float).eps * turning * sizes(lu.solve(P.T @ value), y)

        y, left = corrected(solved, lu.solve, unbalanced, lambda v: P.T @ forces(P @ v), sizes, moved)
        if not left <= UNRESOLVED:
            why = ("a body too slender for double precision" if not hz else "an undamped resonance" if len(held) else
                   "an undamped resonance, or a free body so far below its first one that it moves almost rigidly")
            raise ValueError(f"piezoelectric harmonic solve is singular at {hz:g} Hz to double precision ({why}): "
                             f"rounding can still move the solution by {left:.1e} of itself, more than {UNRESOLVED:g}")
        x = x0 + P @ y
        r = A @ x - b if y is solved else forces(x) - b
        u, phi = x[:nu], scale * x[nu:]
        disp[j] = u.reshape(3, n).T
        pot[j] = phi
        if problem.order == 1:
            energy[j] = u.real @ (problem.K @ u.real), u.imag @ (problem.K @ u.imag)
            inertia[j] = omega ** 2 * (u.real @ (mass @ u.real)), omega ** 2 * (u.imag @ (mass @ u.imag))
            work[j] = abs(u @ (stiffness @ u - omega ** 2 * (mass @ u)))
        react = np.zeros(nu, dtype=dtype)
        react[held] = r[held]
        reaction[j] = react.reshape(3, n).T
        electric = -r[nu:] / scale
        for name, (dofs, _v) in problem.electrodes.items():
            charges[name][j] = number(np.sum(electric[dofs]))
            potentials[name][j] = number(phi[dofs[0]])
    if problem.order == 1:
        jumps = [one for field in (disp.real, disp.imag) for one in _structural_eigen.strain_jumps(mesh, field, elasticity_tensor, problem.c)]
        _structural_eigen.warn_piezoelectric_response(frequencies, jumps, energy, inertia, work)
    omega = 2 * np.pi * frequencies
    current = {name: -1j * omega * q for name, q in charges.items()}
    complex_map = lambda d: MappingProxyType({k: readonly_copy(np.asarray(v, dtype=complex)) for k, v in d.items()})  # noqa
    return PiezoelectricHarmonic3DResult(
        element_order=int(element_order), dof_coordinates=readonly_copy(problem.coords),
        frequency=readonly_copy(frequencies), displacement=readonly_copy(disp.astype(complex)),
        electric_potential=readonly_copy(pot.astype(complex)), charge=complex_map(charges),
        electrode_potential=complex_map(potentials), electrode_current=complex_map(current),
        reaction_force=readonly_copy(reaction.astype(complex)))
