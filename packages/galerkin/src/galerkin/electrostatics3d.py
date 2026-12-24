# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D electrostatics on P1 tetrahedra, with conductors as node sets and a Maxwell capacitance matrix.

Solves ``-div(eps0 eps_r grad V) = rho`` on a galerkin.Mesh3D in metres; see
docs/packages/galerkin/electrostatics_3d.md for the SI contract. It is the 3D counterpart of
galerkin.electrostatics: conductors are node sets held at a potential (a zero-thickness sheet is an
interior node set), the exterior boundary away from a conductor is insulated (zero normal D) and the
conductor charges are read from the assembled reactions, so the energy and charge forms of the
capacitance agree to solver precision and are checked against each other.

The public functions take keyword-only SI registry names; a str for a quantity raises TypeError.
Complex values follow exp(-i omega t): a lossy dielectric is ``eps' (1 + i tan d)`` with ``Im >= 0``,
and the complex capacitance has a positive semidefinite loss matrix ``Im C``. The solve computes in
exp(+i omega t) and converts once on entry (``galerkin._conventions.to_kernel``) and once on exit
(``to_public``). NumPy and SciPy only: a JAX or PyTorch value raises TypeError.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.constants import epsilon_0
from scipy.sparse.csgraph import connected_components

from . import _electrostatics3d_iterate as _iterate
from . import _electrostatics3d_p2 as _p2
from . import _electrostatics_common as common
from . import _electrostatics3d_shared as _shared
from ._conventions import to_kernel, to_public
from ._elimination import Elimination
from ._potential_differences import edge_differences as _edge_differences, flux as _flux
from ._public import ResultSurface, refuse_text
from ._tetra_materials import refuse_live_3d
from .core.checks import readonly_copy
from .core.solve import scipy_solve_dirichlet as _scipy_solve_dirichlet
from .core.tets import refuse_subnormal_volumes as _refuse_subnormal_volumes
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D

__all__ = ["ElectrostaticFactor3D", "Electrostatics3DResult", "solve_electrostatics_3d", "capacitance_matrix_3d"]


@dataclass(frozen=True)
class Electrostatics3DResult(ResultSurface):
    """A 3D electrostatic result in SI: nodal volts, tetrahedral V/m and C/m^2, charges in C.

    Fields: electric_potential (N,) V; electric_field (T,3) V/m and electric_flux_density (T,3)
    C/m^2 (D = eps0 eps_r E) per tetrahedron; relative_permittivity (T,); stored_energy,
    V^T K V / 2 in J (no conjugate); the nodal charges in C: applied_charge (the free charge
    density's load int rho phi_i), reaction_charge (the charge on conductor nodes only, never at
    reference-potential gauges) and residual_charge (K V - f at every node); conductor_node_ids,
    {name: sorted node ids}; charge, {name: C}, the reaction summed per conductor ("ground" included
    when a ground was given); free_charge, the sum of the applied charge in C. Arrays are independent
    read-only snapshots in mesh order. With a complex permittivity the potential, fields, charges and
    energy are complex, in exp(-i omega t). solver_info: None for the direct solve; with ``solver="amg-pcg"`` the path
    ("amg-pcg" or "direct-fallback"), iterations, corrections, last_correction and AMG levels. ``.units`` maps every
    quantity field to its SI unit.
    """
    mesh: Mesh3D
    electric_potential: np.ndarray
    electric_field: np.ndarray
    electric_flux_density: np.ndarray
    relative_permittivity: np.ndarray
    stored_energy: float
    applied_charge: np.ndarray
    reaction_charge: np.ndarray
    residual_charge: np.ndarray
    conductor_node_ids: dict
    charge: dict
    free_charge: float
    solver_info: dict | None = None

    BASIS = "3d"
    PER_DEPTH_KIND = "charges and energies"
    UNITS = MappingProxyType({
        "electric_potential": "V", "electric_field": "V/m", "electric_flux_density": "C/m^2",
        "relative_permittivity": "1", "stored_energy": "J", "applied_charge": "C", "reaction_charge": "C",
        "residual_charge": "C", "charge": "C", "free_charge": "C"})


def _number(value):
    value = np.asarray(value)
    return complex(value) if value.dtype.kind == "c" else float(value)


def _mesh(mesh):
    if not isinstance(mesh, Mesh3D):
        raise TypeError("the 3D electrostatic solve takes a galerkin.Mesh3D (use from_mesher)")
    mesh.check()
    if not mesh.num_tets or not np.all(np.isfinite(mesh.nodes)):
        raise ValueError("electrostatic solve requires a nonempty mesh with finite coordinates")
    try:
        gradients, volumes = _tet_gradients(mesh)
    except np.linalg.LinAlgError as exc:
        raise ValueError("electrostatic mesh has a singular tetrahedron") from exc
    if np.any(volumes <= 0) or not np.all(np.isfinite(volumes)):
        raise ValueError("electrostatic mesh must have positive finite tetrahedron volumes")
    _refuse_subnormal_volumes(volumes)
    return gradients, volumes


def _per_tet(mesh, value, label, scalar):
    """(T,) values from a scalar, a (T,) array or a {region: scalar} table; ``scalar`` checks each."""
    refuse_live_3d(value, label)
    if isinstance(value, Mapping):
        if mesh.regions is None or mesh.region_names is None:
            raise ValueError(f"{label} per region needs mesh.regions and mesh.region_names")
        names = list(mesh.region_names)
        unknown = [k for k in value if k not in names]
        missing = [n for n in names if n not in value]
        if unknown or missing:
            raise ValueError(f"{label} regions must match mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        return np.asarray([scalar(value[n], f"{label} in region {n!r}") for n in names])[mesh.regions]
    a = np.asarray(value)
    if a.ndim == 0:
        return np.full(mesh.num_tets, scalar(value, label))
    if a.shape != (mesh.num_tets,):
        raise ValueError(f"{label} must be a scalar, a region table or one value per tetrahedron, "
                         f"shape ({mesh.num_tets},); got shape {a.shape}")
    values = [scalar(v, label) for v in a.tolist()]
    return np.asarray(values)


def _permittivity(mesh, value):
    """(T,) relative permittivity in the kernel convention (exp(+i omega t))."""
    def scalar(v, label):
        kernel = to_kernel(v) if isinstance(v, (complex, np.complexfloating)) else v
        return common.permittivity_scalar(kernel, label)
    return _per_tet(mesh, value, "relative_permittivity", scalar)


def _density(mesh, value):
    def scalar(v, label):
        if isinstance(v, (bool, np.bool_)):
            raise ValueError(f"{label} must not be a boolean")
        a = np.asarray(v)
        if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
            raise ValueError(f"{label} must be a finite real scalar in C/m^3")
        return float(a)
    if value is None:
        return np.zeros(mesh.num_tets)
    return _per_tet(mesh, value, "free_charge_density", scalar)


def _stiffness(mesh, gradients, volumes, eps_r):
    """``int eps0 eps_r grad phi_j . grad phi_i`` (SciPy CSR, real or complex)."""
    local = np.einsum("tmd,tnd->tmn", gradients, gradients) * (epsilon_0 * eps_r * volumes)[:, None, None]
    rows = np.repeat(mesh.tets, 4, axis=1).reshape(-1)
    cols = np.tile(mesh.tets, (1, 4)).reshape(-1)
    n = mesh.num_nodes
    K = sp.csr_array((local.reshape(-1), (rows, cols)), shape=(n, n))
    K.sum_duplicates()
    if not np.all(np.isfinite(K.data)):
        raise ValueError("assembled electrostatic stiffness exceeds floating-point range")
    return K


class ElectrostaticFactor3D:
    """The stiffness and SuperLU factors that several solves on one mesh and permittivity share.

    Make one, ``ElectrostaticFactor3D()``, and pass it as ``shared_factor`` to ``solve_electrostatics_3d`` and
    ``capacitance_matrix_3d``. The first call assembles and factors; a later call whose conductors, ground and
    reference nodes together hold the same nodes solves with that factor, and one that holds other nodes adds
    its own. The results are those of separate calls, bit for bit. A call with another mesh object, with this
    mesh after its nodes or tetrahedra changed, or with another permittivity raises ValueError. The factors,
    and the potentials of a matrix's columns, stay in memory as long as this object does, and cannot be reached or changed through it. Calls with
    ``solver="amg-pcg"`` share their AMG hierarchies through it in the same way.
    """

    def __init__(self):
        _shared.HELD[self] = {}

    @property
    def factorizations(self) -> int:
        """The number of factors held."""
        return sum(len(entry[3]) for entry in _shared.HELD[self].get("factors", {}).values())

    @property
    def hierarchies(self) -> int:
        """The number of AMG hierarchies held (``solver="amg-pcg"``)."""
        return sum(kept is not None for kept in _shared.HELD[self].get("hierarchies", {}).values())

    @property
    def direct_fallbacks(self) -> int:
        """The number of sets of held nodes whose iteration was given up for a factorization."""
        return len(_shared.HELD[self].get("given up", {}))


def _claim(storage, mesh, eps_r):
    """What an ElectrostaticFactor3D holds, given this mesh's geometry at the first call; ValueError when it
    belongs to another mesh, to this one before it changed, or to another permittivity."""
    if "mesh" not in storage:
        storage["geometry"] = _mesh(mesh)
        storage["mesh"], storage["eps_r"] = mesh, eps_r.copy()
        storage["nodes"], storage["tets"] = np.array(mesh.nodes), np.array(mesh.tets)
    elif mesh is not storage["mesh"]:
        raise ValueError("shared_factor holds the factor of another mesh; use one ElectrostaticFactor3D per mesh")
    elif not (np.array_equal(mesh.nodes, storage["nodes"]) and np.array_equal(mesh.tets, storage["tets"])):
        raise ValueError("shared_factor holds the factor of this mesh before its nodes or tetrahedra changed; use a "
                         "new ElectrostaticFactor3D")
    elif eps_r.dtype != storage["eps_r"].dtype or not np.array_equal(eps_r, storage["eps_r"]):
        raise ValueError("shared_factor holds the factor of another relative_permittivity; use one "
                         "ElectrostaticFactor3D per permittivity")
    return storage


def _shared_for(shared_factor, mesh, relative_permittivity):
    """``(shared dict, eps_r per tetrahedron)`` of a public call."""
    if shared_factor is None:
        shared = {"geometry": _mesh(mesh)}
        return shared, _permittivity(mesh, relative_permittivity)
    if not isinstance(shared_factor, ElectrostaticFactor3D):
        raise TypeError("shared_factor must be a galerkin.electrostatics3d.ElectrostaticFactor3D")
    if not isinstance(mesh, Mesh3D):
        raise TypeError("the 3D electrostatic solve takes a galerkin.Mesh3D (use from_mesher)")
    eps_r = _permittivity(mesh, relative_permittivity)
    return _claim(_shared.HELD[shared_factor], mesh, eps_r), eps_r


def _refuse_text(*values):
    names = ("relative_permittivity", "conductors", "ground", "free_charge_density",
             "reference_electric_potential")
    for name, value in zip(names, values):
        refuse_text(name, value)


def _iterated(K, load, held, shared, direct_fallback, parts):
    """``(increment, correction, info)`` of the iteration (``_electrostatics3d_iterate.solve``). Not accepted: a
    ValueError with ``direct_fallback=False``, else a RuntimeWarning, and the caller factors; the other solves with the
    same held nodes then factor at once."""
    shared = {} if shared is None else shared
    key = tuple(sorted(node for (node,) in held))
    given_up = shared.setdefault("given up", {})
    if key in given_up and direct_fallback:
        return None, None, dict(given_up[key])
    increment, correction, info = _iterate.solve(K, load, held, shared.setdefault("hierarchies", {}), parts)
    if increment is None:
        where = f'solver="amg-pcg" was not accepted on {K.shape[0] - len(held):,} unknowns: {info["reason"]}'
        if not direct_fallback:
            raise ValueError(f"{where}; direct_fallback is off, so nothing was factored")
        warnings.warn(f"{where}; solved by the direct factorization instead", RuntimeWarning, stacklevel=4)
        given_up[key] = info
    return increment, correction, info


#: A direct solve of a real permittivity is factored by nested dissection (``_elimination``) from this many couplings in
#: a section of the mesh on. Between concentric spheres it took 0.8 s against 0.7 s at 25,350 couplings, 1.2 s against
#: 2.3 s at 27,830 and 10.4 s against 73.5 s at 85,218 (48,678 unknowns).
DISSECTION_COUPLINGS = 27000


def _solve(mesh, *, eps_r, conductors, ground, density, reference_potential, shared=None, solver="direct",
           direct_fallback=True):
    """The solve in the kernel convention; returns the raw outputs (all exp(+i omega t))."""
    info = None
    gradients, volumes = shared["geometry"] if shared and "geometry" in shared else _mesh(mesh)
    n = mesh.num_nodes
    for label, value in (("conductors", conductors), ("ground", ground),
                         ("reference_electric_potential", reference_potential)):
        if isinstance(value, Mapping):
            refuse_live_3d(list(value.values()), label)
        else:
            refuse_live_3d(value, label)
    sets = common.conductors(conductors, ground, n)
    gauges = common.gauges(reference_potential, n)
    load = np.zeros(n)
    np.add.at(load, mesh.tets, (density * volumes / 4.0)[:, None])
    if not np.all(np.isfinite(load)):
        raise ValueError("assembled free charge exceeds floating-point range")
    if shared is not None and "stiffness" in shared:
        K = shared["stiffness"]
    else:
        K = _stiffness(mesh, gradients, volumes, eps_r)
        if shared is not None:
            shared["geometry"] = (gradients, volumes)
            shared["stiffness"] = K
    prescribed = {int(node): volts for nodes, volts in sets.values() for node in nodes}
    for node in gauges:
        if node in prescribed:
            raise ValueError("reference_electric_potential is unnecessary on a conductor node")
    count, labels = connected_components(K, directed=False)
    anchored = np.zeros(count, dtype=bool)
    offsets = np.zeros(count)
    for node, value in prescribed.items():
        if not anchored[labels[node]]:
            offsets[labels[node]] = value
            anchored[labels[node]] = True
    for component in range(count):
        selected = [node for node in gauges if labels[node] == component]
        if anchored[component]:
            if selected:
                raise ValueError("reference_electric_potential is unnecessary on a conductor component")
            continue
        nodes = labels == component
        if abs(np.sum(load[nodes])) > 1e-12 * np.sum(np.abs(load[nodes])):
            raise ValueError(f"incompatible net free charge on component {component} without a conductor")
        if len(selected) != 1:
            raise ValueError("exactly one reference_electric_potential node is required per component "
                             "without a conductor")
        offsets[component] = gauges[selected[0]]
    bc = {(node,): value - offsets[labels[node]] for node, value in (prescribed | gauges).items()}
    if solver == "amg-pcg":
        increment, correction, info = _iterated(K, load, bc, shared, direct_fallback, labels)
    if info is not None and info["path"] == "amg-pcg":
        differences = _edge_differences(K, increment)
    else:
        try:
            cache = shared.setdefault("factors", {}) if shared is not None else {}
            # A real permittivity is positive and every component holds a prescribed node, so the free block is
            # symmetric positive definite: a symmetric ordering (spd_splu) fills it far less. A lossy (complex
            # symmetric) one keeps the default ordering with pivoting.
            real = K.dtype.kind == "f"

            def ordered(free):
                return Elimination(mesh.nodes[free], DISSECTION_COUPLINGS)
            increment = _scipy_solve_dirichlet(K, load.astype(K.dtype), bc, factor=True, cache=cache, spd=real,
                                               ordered=ordered if real else None)
            # One correction with the same factor, from the residual of the potential differences. The potential
            # stays the sum of two arrays: next to a large permittivity its differences are smaller than the
            # rounding of one array.
            differences = _edge_differences(K, increment)
            correction = _scipy_solve_dirichlet(K, load - _flux(K, differences), dict.fromkeys(bc, 0.0),
                                                factor=True, cache=cache, spd=real,
                                                ordered=ordered if real else None)
        except (RuntimeError, ValueError) as exc:
            raise ValueError("singular or ill-conditioned electrostatic system") from exc
    differences = differences + _edge_differences(K, correction)
    residual = _flux(K, differences) - load
    vertices = mesh.tets
    local = ((increment[vertices[:, 1:]] - increment[vertices[:, :1]])
             + (correction[vertices[:, 1:]] - correction[vertices[:, :1]]))
    increment = increment + correction
    potential = increment + offsets[labels]
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)        # includes gauges: no hidden charge
    if not np.all(np.isfinite(potential)) or not np.all(np.isfinite(residual)):
        raise ValueError("nonfinite electrostatic solution or residual")
    if any(increment[node] != value for (node,), value in bc.items()):
        raise ValueError("electrostatic solve moved a prescribed potential")
    if not _iterate.residual_excess(K, load, differences, residual, free, labels) <= _iterate.RESIDUAL:
        raise ValueError("electrostatic solve failed the normalized free residual tolerance")
    reaction = np.zeros(n, dtype=residual.dtype)
    reaction[fixed] = residual[fixed]
    for component in range(count):
        nodes = labels == component
        balance = max(np.sum(abs(reaction[nodes]) + abs(load[nodes])), np.finfo(float).tiny)
        if abs(np.sum(reaction[nodes]) + np.sum(load[nodes])) > 1e-10 * balance:
            raise ValueError("electrostatic solve failed component charge balance")
    electric = -np.einsum("ti,tij->tj", local, gradients[:, 1:])
    displacement = (epsilon_0 * eps_r)[:, None] * electric
    common.check_charges(sets, residual, load, *common.element_flux(
        n, vertices, volumes[:, None], gradients[:, None], displacement[:, None]))
    energy = 0.5 * (increment @ (residual + load))
    if not all(np.all(np.isfinite(v)) for v in (electric, displacement, energy)):
        raise ValueError("electrostatic fields or energy exceed floating-point range")
    charge = {name: _number(np.sum(reaction[nodes])) for name, (nodes, _) in sets.items()}
    conductor_nodes = {name: readonly_copy(nodes) for name, (nodes, _) in sets.items()}
    return {"potential": potential, "increment": increment, "electric": electric, "displacement": displacement,
                "energy": _number(energy), "load": load, "reaction": reaction, "residual": residual,
                "conductor_nodes": conductor_nodes, "charge": charge, "total": _number(np.sum(load)),
                "solver_info": info}


def solve_electrostatics_3d(mesh: Mesh3D, *, relative_permittivity, conductors, ground=None,
                            free_charge_density=None, reference_electric_potential=None,
                            shared_factor=None, solver="direct", direct_fallback=True) -> Electrostatics3DResult:
    """Solve ``-div(eps0 eps_r grad V) = rho`` with P1 tetrahedra in metres.

    relative_permittivity: a scalar, a ``{region name: value}`` table (mesh.region_names) or one value
    per tetrahedron, (T,); real > 0, or complex with Re > 0 and Im >= 0 (exp(-i omega t):
    ``eps' (1 + i tan d)``). conductors: ``{name: (node ids, volts)}`` or ``{node index: volts}``;
    ground: node ids at 0 V. Conductors and the ground must not share nodes. free_charge_density:
    C/m^3 as a scalar, a region table or (T,), constant on each tetrahedron (the P1 load is then exact,
    rho V/4 per vertex). reference_electric_potential: ``{node: volts}``, exactly one node per connected
    component that has no conductor (its net free charge must vanish). The boundary away from the
    conductors is insulated. shared_factor: an ElectrostaticFactor3D whose stiffness and factor this call
    uses and fills. solver: "direct" (default) or "amg-pcg", conjugate gradients with an algebraic multigrid
    preconditioner for a real permittivity (galerkin._electrostatics3d_iterate; needs the optional PyAMG,
    galerkin[amg]). An iteration that is not accepted is solved directly with a RuntimeWarning, or refused with
    direct_fallback=False. Returns an Electrostatics3DResult. NumPy only: a JAX or PyTorch value
    raises TypeError; a 3x3 permittivity tensor raises ValueError.
    """
    _refuse_text(relative_permittivity, conductors, ground, free_charge_density, reference_electric_potential)
    _iterate.require(solver, direct_fallback)
    shared, eps_r = _shared_for(shared_factor, mesh, relative_permittivity)
    _refuse_lossy_iteration(solver, eps_r)
    density = _density(mesh, free_charge_density)
    raw = _solve(mesh, eps_r=eps_r, conductors=conductors, ground=ground, density=density,
                 reference_potential=reference_electric_potential, shared=shared, solver=solver,
                 direct_fallback=direct_fallback)
    frozen = (lambda v: readonly_copy(to_public(v)))
    return Electrostatics3DResult(
        mesh, frozen(raw["potential"]), frozen(raw["electric"]), frozen(raw["displacement"]),
        frozen(eps_r), to_public(raw["energy"]), frozen(raw["load"]), frozen(raw["reaction"]),
        frozen(raw["residual"]), MappingProxyType(raw["conductor_nodes"]),
        MappingProxyType({name: to_public(q) for name, q in raw["charge"].items()}), raw["total"],
        raw["solver_info"])


def _refuse_lossy_iteration(solver, eps_r):
    if solver == "amg-pcg" and eps_r.dtype.kind == "c":
        raise ValueError('relative_permittivity: solver="amg-pcg" takes a real permittivity (conjugate gradients need '
                         'a positive definite matrix); a lossy one needs solver="direct"')


def capacitance_matrix_3d(mesh: Mesh3D, *, relative_permittivity, conductors, ground=None, shared_factor=None,
                          solver="direct", direct_fallback=True, element_order=1):
    """Maxwell capacitance matrix (F) of the named conductors against ``ground``.

    relative_permittivity: as for solve_electrostatics_3d. conductors: ``{name: node ids}`` in matrix
    order; ground: node ids at 0 V (required, nonempty). Column j is the solve with conductor j at 1 V
    and every other conductor and the ground at 0 V; entry (i, j) is the charge on conductor i (the
    reaction sum). One stiffness and one factor of its free block serve every column. The energy
    ``int E_i . D_j``, summed over the tetrahedra, is computed as well and must agree with it to 1e-10
    of the largest charge entry (ValueError otherwise); the charge matrix is then symmetrised,
    ``(C + C^T)/2``, and returned. A complex permittivity gives a complex matrix whose loss matrix
    ``Im C`` is positive semidefinite.
    shared_factor: an ElectrostaticFactor3D, for example the one a solve_electrostatics_3d call on the same
    conductors filled; the matrix then needs no factorization of its own.
    solver, direct_fallback: as for solve_electrostatics_3d; one AMG hierarchy serves every column.
    element_order: 1 (linear tetrahedra, the default and the path of every earlier release) or 2 (quadratic,
    10-node tetrahedra on the same straight-sided mesh). With 2, a vertex keeps the potential of the conductor or
    ground that holds it and the midpoint of an edge whose two endpoints the same one holds takes that potential
    too (the potential order 1 gives that edge), so with a real permittivity the matrix of order 2 is at most the
    one of order 1 on the same mesh (``C_ii`` from above). Charges are the reactions summed over the held nodes;
    the energy route sums ``V_i^T K_e V_j`` over the element matrices. ``shared_factor`` is not taken with 2.
    """
    _refuse_text(relative_permittivity, conductors, ground)
    _iterate.require(solver, direct_fallback)
    order = _p2.require(element_order, shared_factor)
    if (not isinstance(conductors, Mapping) or not conductors
            or not all(isinstance(k, str) for k in conductors)):
        raise ValueError("conductors must map at least one conductor name to its node ids")
    if "ground" in conductors:
        raise ValueError("'ground' is the name of the ground argument; rename that conductor")
    if ground is None:
        raise ValueError("capacitance_matrix_3d needs ground node ids")
    shared, eps_r = _shared_for(shared_factor, mesh, relative_permittivity)
    _refuse_lossy_iteration(solver, eps_r)
    if order == 2:
        for label, value in (("conductors", conductors), ("ground", ground)):
            refuse_live_3d(list(value.values()) if isinstance(value, Mapping) else value, label)
        charge = _p2.capacitance_matrix(mesh, eps_r=eps_r, conductors=conductors, ground=ground, solver=solver,
                                        direct_fallback=direct_fallback)
        return to_public(0.5 * (charge + charge.T))
    density = np.zeros(mesh.num_tets)
    names = list(conductors)
    results = []
    for excited in names:
        spec = {name: (nodes, 1.0 if name == excited else 0.0) for name, nodes in conductors.items()}
        results.append(_solve(mesh, eps_r=eps_r, conductors=spec, ground=ground, density=density,
                              reference_potential=None, shared=shared, solver=solver, direct_fallback=direct_fallback))
    if shared_factor is not None:
        fixed = _shared.held_nodes({**conductors, "ground": ground})
        shared.setdefault("alone", {}).update({(fixed.tobytes(), _shared.held_nodes({name: conductors[name]}).tobytes()): readonly_copy(r["potential"])
                                               for name, r in zip(names, results)})
    # The energy route integrates E_i . D_j over the tetrahedra: it reads neither the stiffness nor the reactions.
    volumes = shared["geometry"][1]
    energy = np.array([[volumes @ np.einsum("tj,tj->t", a["electric"], b["displacement"]) for b in results]
                       for a in results])
    charge = np.array([[r["charge"][name] for r in results] for name in names])
    scale = max(np.max(np.abs(charge)), np.finfo(float).tiny)
    if np.max(np.abs(energy - charge)) > common.ROUTE_TOLERANCE * scale:
        raise ValueError("capacitance energy and charge routes disagree beyond 1e-10 of the largest entry")
    return to_public(0.5 * (charge + charge.T))
